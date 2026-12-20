// Native adOCCT port of the line/arc profiles used in SolidGrad's moment studies.
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <GProp_GProps.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Wire.hxx>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <gp_Circ.hxx>
#include <gp_Trsf.hxx>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

using R = Standard_Real;
using Vars = std::vector<R>;
using Clock = std::chrono::steady_clock;
using Shape = TopoDS_Shape;
constexpr double pi = M_PI, rad = pi / 180.;
struct Case {
  int clip, cut, split, reverse, swap;
  double slope, scale;
  int n;
  std::array<double, 8> v;
};

// Optional diagnostic copying the original sketch/extrude/pose order.
const bool placeAfter = std::getenv("ADOCCT_PLACE_AFTER") != nullptr;

Shape model(const Case &s, const Vars &x) {
  R r = x[0], ang = x[s.clip ? 3 : 2] * rad, ca = Cos(ang), sa = Sin(ang);
  R X = s.clip ? x[1] : R(10. + x[3]), Y = s.clip ? x[2] : R(7.5);
  if (placeAfter) {
    ca = 1.;
    sa = 0.;
  }
  const gp_Dir up(0., 0., 1.), ux(ca, sa, 0.);
  auto pt = [&](R u, R v) {
    if (placeAfter)
      return gp_Pnt(u, v, 0.);
    return gp_Pnt(X + ca * u - sa * v, Y + sa * u + ca * v, -s.scale);
  };
  BRepBuilderAPI_MakeWire wire;
  auto line = [&](gp_Pnt p, gp_Pnt q) {
    wire.Add(BRepBuilderAPI_MakeEdge(p, q).Edge());
  };
  auto arc = [&](R u, R radius, double t, double t2) {
    const gp_Circ circle(gp_Ax2(pt(u, 0.), up, ux), radius);
    wire.Add(BRepBuilderAPI_MakeEdge(circle, R(t), R(t2)).Edge());
  };
  const double c = s.slope, b = std::acos(c), sn = std::sqrt(1. - c * c);
  if (s.clip) {
    arc(0., r, std::asin(c), 73. * rad);
    arc(0., r, 73. * rad, pi - std::asin(c));
    line(pt(-r * sn, r * c), pt(r * sn, r * c));
  } else {
    R a = x[1] * .5, q = r - x[1] * c;
    line(pt(-a + r * c, -r * sn), pt(a + q * c, -q * sn));
    if (s.split) {
      arc(a, q, -b, 0.);
      arc(a, q, 0., b);
    } else
      arc(a, q, -b, b);
    line(pt(a + q * c, q * sn), pt(-a + r * c, r * sn));
    if (s.split) {
      arc(-a, r, b, pi);
      arc(-a, r, pi, 2. * pi - b);
    } else
      arc(-a, r, b, 2. * pi - b);
  }
  TopoDS_Wire w = wire.Wire();
  if (s.reverse)
    w.Reverse();
  Shape face = BRepBuilderAPI_MakeFace(w).Face();
  Shape tool =
      BRepPrimAPI_MakePrism(face, gp_Vec(0., 0., 12. * s.scale)).Shape();
  if (placeAfter) {
    gp_Trsf move;
    move.SetRotation(gp_Ax1(gp_Pnt(0., 0., 0.), up), ang);
    move.SetTranslationPart(gp_Vec(X, Y, -s.scale));
    tool = BRepBuilderAPI_Transform(tool, move).Shape();
  }
  Shape out = tool;
  if (s.clip) {
    Shape box = BRepPrimAPI_MakeBox(x[4], 10. * s.scale, x[5]).Shape();
    out = BRepAlgoAPI_Common(s.swap ? tool : box, s.swap ? box : tool).Shape();
  } else if (s.cut) {
    Shape box = BRepPrimAPI_MakeBox(20., 15., 10.).Shape();
    out = BRepAlgoAPI_Cut(box, tool).Shape();
  }
  if (s.n > 4) {
    gp_Trsf pose;
    pose.SetRotation(gp_Ax1(gp_Pnt(0., 0., 0.), gp_Dir(1., 0., 0.)),
                     x[s.clip ? 6 : 4] * rad);
    if (s.clip)
      pose.SetTranslationPart(gp_Vec(x[7], 0., 0.));
    out = BRepBuilderAPI_Transform(out, pose).Shape();
  }
  if (out.IsNull())
    throw std::runtime_error("null");
  return out;
}
Vars moments(const Shape &shape, bool inertia) {
  GProp_GProps p;
  BRepGProp::VolumeProperties(shape, p, R(1e-14));
  if (inertia) {
    auto m = p.MatrixOfInertia();
    return {m.Value(1, 1), m.Value(2, 2), m.Value(3, 3),
            m.Value(1, 2), m.Value(1, 3), m.Value(2, 3)};
  }
  R v = p.Mass();
  gp_Pnt c = p.CentreOfMass();
  return {v, v * c.X(), v * c.Y(), v * c.Z()};
}
double us(Clock::time_point a, Clock::time_point b) {
  return std::chrono::duration<double, std::micro>(b - a).count();
}
void run(const Case &s, int mode) {
  bool inertia = mode == 3 || mode == 4;
  if (mode == 4)
    mode = 0; // Passive inertia for fresh differences.
  auto &tape = R::getTape();
  Vars x(s.v.begin(), s.v.begin() + s.n);
  auto start = Clock::now();
  tape.reset();
  if (mode) {
    tape.setActive();
    for (auto &q : x)
      tape.registerInput(q);
  }
  Shape shape = model(s, x);
  auto made = Clock::now();
  Vars y = moments(shape, inertia);
  const double ws[4] = {-.2, .4, .3, -.6}, wc[4] = {.2, -.5, .6, .1};
  std::vector<double> grads;
  grads.reserve(5 * s.n);
  if (mode)
    for (auto &q : y)
      tape.registerOutput(q);
  tape.setPassive();
  auto forward = Clock::now();
  auto sweep = [&](int k) {
    for (size_t j = 0; j < y.size(); j++)
      y[j].setGradient(k < 0 ? (inertia ? 1. : (s.clip ? wc : ws)[j])
                             : double(int(j) == k));
    tape.evaluate();
    for (auto &q : x)
      grads.push_back(q.getGradient());
  };
  if (mode)
    sweep(-1);
  auto backward = Clock::now();
  if (mode >= 2)
    for (int k = 0; k < int(y.size()); k++) {
      tape.clearAdjoints();
      sweep(k);
    }
  int solids = 0, valid = -1;
  if (mode >= 2) {
    for (TopExp_Explorer it(shape, TopAbs_SOLID); it.More(); it.Next())
      ++solids;
    valid = BRepCheck_Analyzer(shape).IsValid();
  }
  std::cout << "ROW " << valid << " " << solids << " " << us(start, made) << " "
            << us(made, forward) << " " << us(forward, backward);
  for (auto &q : y)
    std::cout << " " << q.getValue();
  for (double g : grads)
    std::cout << " " << g;
  std::cout << std::endl;
}
int main() {
  std::cout << std::setprecision(17);
  int mode;
  Case s{};
  while (std::cin >> mode >> s.clip >> s.cut >> s.split >> s.reverse >>
         s.swap >> s.slope >> s.scale >> s.n) {
    if (s.n != 4 && s.n != 5 && s.n != 8)
      return 2;
    for (int i = 0; i < s.n; i++)
      if (!(std::cin >> s.v[i]))
        return 2;
    try {
      run(s, mode);
    } catch (const Standard_Failure &e) {
      R::getTape().setPassive();
      std::cout << "ERR " << e.GetMessageString() << std::endl;
    } catch (const std::exception &e) {
      R::getTape().setPassive();
      std::cout << "ERR " << e.what() << std::endl;
    }
  }
}
