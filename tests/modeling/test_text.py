"""Lettering against areas worked out from the outlines of small fonts made here."""
import io

import pytest
import torch

import solidgrad as sg

pytest.importorskip("uharfbuzz")
fea = pytest.importorskip("fontTools.feaLib.builder")
from fontTools.fontBuilder import FontBuilder  # noqa: E402
from fontTools.pens.t2CharStringPen import T2CharStringPen  # noqa: E402
from fontTools.pens.ttGlyphPen import TTGlyphPen  # noqa: E402

EM = 1000


def ring(pen, x, y, r, turn):
    """Four quadratic quarters. They enclose `10/3 r^2`."""
    way = [(1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)][::turn]
    points = [(x + r * a, y + r * b) for a, b in way]
    if turn < 0:
        points = points[-1:] + points[:-1]
    pen.moveTo(points[0])
    for i in range(1, 8, 2):
        pen.qCurveTo(points[i], points[(i + 1) % 8])
    pen.closePath()


def box(pen, x0, y0, x1, y1, turn=1):
    points = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)][::turn]
    pen.moveTo(points[0])
    for p in points[1:]:
        pen.lineTo(p)
    pen.closePath()


def draw_o(pen):
    ring(pen, 300, 300, 300, 1)
    ring(pen, 300, 300, 150, -1)


def draw_target(pen):
    draw_o(pen)
    ring(pen, 300, 300, 60, 1)


def draw_plus(pen):
    # Two bars that overlap, as in variable fonts, around a hole in only one of them.
    box(pen, 0, 200, 600, 400)
    box(pen, 200, 0, 400, 600)
    box(pen, 50, 250, 150, 350, -1)


def draw_stroke(pen):
    box(pen, 100, 0, 200, 700)
    # Out and back on one line, as in some released fonts.
    pen.moveTo((100, 50))
    pen.lineTo((100, 300))
    pen.closePath()


GLYPHS = {
    "O": (draw_o, 10 / 3 * (300**2 - 150**2)),
    "T": (draw_target, 10 / 3 * (300**2 - 150**2 + 60**2)),
    "P": (draw_plus, 2 * 600 * 200 - 200**2 - 100**2),
    "I": (draw_stroke, 100 * 700),
}


def finish(fb, names, left):
    fb.setupHorizontalMetrics({n: (700, left.get(n, 0)) for n in names})
    fb.setupHorizontalHeader(ascent=800, descent=-200)
    fb.setupNameTable({"familyName": "Test", "styleName": "Regular"})
    fb.setupOS2()
    fb.setupPost()


def saved(fb):
    out = io.BytesIO()
    fb.save(out)
    return out.getvalue()


@pytest.fixture(scope="module")
def font():
    names = [".notdef", "space", *GLYPHS]
    fb = FontBuilder(EM, isTTF=True)
    fb.setupGlyphOrder(names)
    fb.setupCharacterMap({32: "space", **{ord(n): n for n in GLYPHS}})
    glyphs = {n: TTGlyphPen(None).glyph() for n in names[:2]}
    for name, (draw, _) in GLYPHS.items():
        pen = TTGlyphPen(None)
        draw(pen)
        glyphs[name] = pen.glyph()
    fb.setupGlyf(glyphs)
    finish(fb, names, {"I": 100})
    fea.addOpenTypeFeaturesFromString(fb.font, "feature kern { pos I O -80; } kern;")
    return saved(fb)


@pytest.fixture(scope="module")
def cubic_font():
    """A font with cubic curves. One handle has no length."""
    pen = T2CharStringPen(700, None)
    pen.moveTo((0, 0))
    pen.lineTo((600, 0))
    pen.curveTo((600, 0), (600, 600), (0, 600))
    pen.closePath()
    fb = FontBuilder(EM, isTTF=False)
    fb.setupGlyphOrder([".notdef", "D"])
    fb.setupCharacterMap({ord("D"): "D"})
    blank = T2CharStringPen(700, None).getCharString()
    fb.setupCFF("Test", {}, {".notdef": blank, "D": pen.getCharString()}, {})
    finish(fb, [".notdef", "D"], {})
    return saved(fb)


def measures(part, m):
    """Volume and centroid, with the rates of the volume."""
    program = m.compile(part)
    theta = program.initial_theta().double().detach().requires_grad_(True)
    out = program.integrals(theta)
    out[0].backward()
    program.capture(theta.detach())
    volume = out[0].item()
    return volume, [x / volume for x in out[2:5].tolist()], theta.grad.tolist()


@pytest.mark.parametrize("letter", GLYPHS)
def test_letters_have_the_area_of_their_outlines(font, letter):
    m = sg.Model()
    size, depth = m.param("size", 20.0), m.param("depth", 3.0)
    volume, _, rates = measures(m.xy().text(letter, size, font=font).extrude(depth), m)
    share = GLYPHS[letter][1] / EM**2
    assert volume == pytest.approx(share * 400.0 * 3.0, rel=1e-12)
    assert rates == pytest.approx([share * 2 * 20.0 * 3.0, share * 400.0], rel=1e-10)


def test_a_handle_without_length_moves_less_than_the_fonts_rounding(cubic_font):
    m = sg.Model()
    volume, _, _ = measures(m.xy().text("D", 10.0, font=cubic_font).extrude(1.0), m)
    # The outline as drawn, by Green's theorem.
    t = torch.linspace(0, 1, 2001, dtype=torch.float64)
    x, y = 600 * ((1 - t) ** 3 + 3 * t * (1 - t)), 600 * (3 * t**2 * (1 - t) + t**3)
    area = torch.trapezoid(0.5 * x, y) - torch.trapezoid(0.5 * y, x)
    assert volume == pytest.approx(area.item() / EM**2 * 100.0, rel=1e-3)


def test_a_word_is_kerned_and_placed(font):
    def middle(text, **options):
        m = sg.Model()
        return measures(m.xy().text(text, 10.0, font=font, **options).extrude(1.0), m)

    area = {n: a / EM**2 * 100.0 for n, (_, a) in GLYPHS.items()}
    whole = area["I"] + area["O"]
    for features, gap in ((None, 6.2), ({"kern": False}, 7.0)):
        volume, (x, _, z), _ = middle("IO", features=features)
        assert volume == pytest.approx(whole, rel=1e-12)
        assert x == pytest.approx((area["I"] * 1.5 + area["O"] * (gap + 3.0)) / whole, rel=1e-12)
        assert z == pytest.approx(0.5, rel=1e-12)
    _, (x, y, _), _ = middle("O O", halign="center", valign="center", spacing=0.1)
    assert (x, y) == pytest.approx((0.0, 0.0), abs=1e-12)
    # Each line is centred by itself, and lines lie `leading` apart.
    _, (x, y, _), _ = middle("O\nOO", halign="center", leading=1.2)
    assert (x, y) == pytest.approx((0.0, 3.0 - 12.0 * 2 / 3), abs=1e-12)
    _, (x, y, _), _ = middle("O", halign="right", valign="top", x=4.0, y=5.0)
    assert (x, y) == pytest.approx((1.0, 2.0), abs=1e-12)


def test_a_part_can_be_engraved(font, tmp_path):
    m = sg.Model()
    size, deep = m.param("size", 8.0), m.param("deep", 0.5)
    plate = m.cube(24.0, 12.0, 2.0)
    words = m.xy(2.0 - deep).text(
        "TOP", size, font=font, x=12.0, y=6.0, halign="center", valign="center"
    )
    part = plate - words.extrude(1.0)
    volume, _, rates = measures(part, m)
    share = sum(GLYPHS[n][1] for n in "TOP") / EM**2
    assert volume == pytest.approx(576.0 - share * 64.0 * 0.5, rel=1e-12)
    assert rates == pytest.approx([-share * 2 * 8.0 * 0.5, -share * 64.0], rel=1e-10)

    import cadquery as cq

    program = m.compile(part)
    path = tmp_path / "plate.step"
    program.export_step(program.initial_theta(), str(path))
    again = cq.importers.importStep(str(path)).val()
    assert again.isValid()
    assert again.Volume() == pytest.approx(volume, rel=1e-6)


def test_text_that_cannot_be_drawn_is_refused(font):
    frame = sg.Model().xy()
    with pytest.raises(ValueError, match="no glyph for 'x'"):
        frame.text("Ox", 5.0, font=font)
    with pytest.raises(ValueError, match="nothing to draw"):
        frame.text(" ", 5.0, font=font)
    with pytest.raises(ValueError, match="no axis"):
        frame.text("O", 5.0, font=font, variations={"wght": 700})
    with pytest.raises(ValueError, match="halign"):
        frame.text("O", 5.0, font=font, halign="middle")
    with pytest.raises(ValueError, match="no glyphs"):
        frame.text("O", 5.0, font=b"not a font")
