//! Reading STEP files. Files of other programs are read in
//! `tests/integration/test_read_step.py`.

mod common;

use common::build;
use solidgrad_kernel::*;
use std::f64::consts::PI;

fn one(text: &str) -> Part {
    let mut parts = read_step(text).unwrap();
    assert_eq!(parts.len(), 1);
    parts.remove(0)
}

fn close(a: f64, b: f64, tol: f64, what: &str) {
    let size = b.abs().max(1.0);
    assert!((a - b).abs() <= tol * size, "{what}: {a} against {b}");
}

fn same(text: &str, m: &Measure, tol: f64, what: &str) {
    let part = one(text);
    let solid = part
        .solid
        .as_ref()
        .unwrap_or_else(|e| panic!("{what}: {e}"));
    let read = solid.measure().unwrap();
    let centre = part.place.value();
    let centre = centre.point(&[0, 1, 2].map(|i| read.centroid[i].value));
    close(read.volume.value, m.volume.value, tol, what);
    close(read.area.value, m.area.value, tol, what);
    for i in 0..3 {
        close(centre[i], m.centroid[i].value, tol, what);
    }
}

#[test]
fn written_parts_are_read_again() {
    let parts: [(&str, &[f64]); 17] = [
        ("slanted_hole", &[40.0, 30.0, 8.0, 3.0, 25.0, 20.0, 15.0]),
        ("l_bracket", &[6.0]),
        ("equal_tee", &[8.0]),
        ("tee", &[8.0, 40.0, 5.0, 25.0, 20.0, 0.0]),
        ("cone_cross_hole", &[12.0, 6.0, 2.0]),
        ("slotted_plate", &[9.0, 4.0, 20.0, 8.0]),
        ("wavy_block_with_side_hole", &[12.0, 3.0, 2.0]),
        ("half_torus", &[15.0, 5.0, 20.0]),
        ("drilled_torus", &[15.0, 5.0, 2.0]),
        ("pointed_ball", &[3.0, 0.0, 9.0, 360.0]),
        // Corners on the axis between two flat faces, in one plane or not.
        ("pointed_ball", &[3.0, 0.0, 9.0, 180.0]),
        ("pointed_ball", &[-3.0, 0.0, 9.0, 180.0]),
        ("pointed_ball", &[-3.0, 0.0, 9.0, 250.0]),
        ("twisted_loft", &[10.0, 7.0, 20.0]),
        ("cut_spring", &[1.0, 6.0, 9.0]),
        ("rounded_tee", &[8.0, 1.0]),
        ("leaning_beveled_top", &[4.0, -6.0, 2.0]),
    ];
    for (name, values) in parts {
        let solid = build(name, &Var::parameters(values)).unwrap();
        same(
            &solid.to_step().unwrap(),
            &solid.measure().unwrap(),
            1e-8,
            name,
        );
    }
}

/// How the side of the cylinder below is written.
const ROUND: &str = "CYLINDRICAL_SURFACE('',#13,5.)";

/// The same side as a weighted spline of four quarter turns.
fn weighted() -> String {
    let w = 0.5f64.sqrt();
    let ring = [
        (5, 0),
        (5, 5),
        (0, 5),
        (-5, 5),
        (-5, 0),
        (-5, -5),
        (0, -5),
        (5, -5),
        (5, 0),
    ];
    let (mut nets, mut weights, mut points) = (vec![], vec![], String::new());
    for (i, (x, y)) in ring.iter().enumerate() {
        let id = 100 + 2 * i;
        nets.push(format!("(#{id},#{})", id + 1));
        let k = if i % 2 == 1 { w } else { 1.0 };
        weights.push(format!("({k},{k})"));
        points += &format!("#{id}=CARTESIAN_POINT('',({x}.,{y}.,-1.));\n");
        points += &format!("#{}=CARTESIAN_POINT('',({x}.,{y}.,9.));\n", id + 1);
    }
    let (nets, weights) = (nets.join(","), weights.join(","));
    format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,1,({nets}),.UNSPECIFIED.,.T.,.F.,.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(2,2),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.)\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({weights}))\
         REPRESENTATION_ITEM('')SURFACE());\n{points}#99=DIRECTION('',(0.,0.,1.))"
    )
}

/// A cylinder of radius 5 and height 8 with a seam, as most programs write it. The
/// corners and the seam are off by `slip`.
fn seamed(side: &str, unit: &str, slip: f64) -> String {
    let x = 5.0 + slip;
    format!(
        "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n\
        #1=CARTESIAN_POINT('',({x:?},0.,0.));\n#2=CARTESIAN_POINT('',({x:?},0.,8.));\n\
        #3=VERTEX_POINT('',#1);\n#4=VERTEX_POINT('',#2);\n\
        #5=DIRECTION('',(0.,0.,1.));\n#6=DIRECTION('',(1.,0.,0.));\n\
        #7=VECTOR('',#5,1.);\n#8=LINE('',#1,#7);\n\
        #11=CARTESIAN_POINT('',(0.,0.,0.));\n#12=CARTESIAN_POINT('',(0.,0.,8.));\n\
        #13=AXIS2_PLACEMENT_3D('',#11,#5,#6);\n#14=AXIS2_PLACEMENT_3D('',#12,#5,#6);\n\
        #15=CIRCLE('',#13,5.);\n#16=CIRCLE('',#14,5.);\n\
        #21=EDGE_CURVE('',#3,#3,#15,.T.);\n#22=EDGE_CURVE('',#4,#4,#16,.T.);\n\
        #23=EDGE_CURVE('',#3,#4,#8,.T.);\n\
        #31=ORIENTED_EDGE('',*,*,#21,.T.);\n#32=ORIENTED_EDGE('',*,*,#23,.T.);\n\
        #33=ORIENTED_EDGE('',*,*,#22,.F.);\n#34=ORIENTED_EDGE('',*,*,#23,.F.);\n\
        #35=ORIENTED_EDGE('',*,*,#21,.F.);\n#36=ORIENTED_EDGE('',*,*,#22,.T.);\n\
        #41=EDGE_LOOP('',(#31,#32,#33,#34));\n#42=EDGE_LOOP('',(#35));\n#43=EDGE_LOOP('',(#36));\n\
        #44=FACE_OUTER_BOUND('',#41,.T.);\n#45=FACE_OUTER_BOUND('',#42,.T.);\n\
        #46=FACE_OUTER_BOUND('',#43,.T.);\n\
        #51={side};\n#52=PLANE('',#13);\n#53=PLANE('',#14);\n\
        #61=ADVANCED_FACE('',(#44),#51,.T.);\n#62=ADVANCED_FACE('',(#45),#52,.F.);\n\
        #63=ADVANCED_FACE('',(#46),#53,.T.);\n\
        #71=CLOSED_SHELL('',(#61,#62,#63));\n#72=MANIFOLD_SOLID_BREP('bar',#71);\n\
        #80={unit};\n\
        #81=(NAMED_UNIT(*)SI_UNIT($,.RADIAN.)PLANE_ANGLE_UNIT());\n\
        #82=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#80,#81))\
        REPRESENTATION_CONTEXT('',''));\n\
        #83=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#13,#72),#82);\n\
        ENDSEC;\nEND-ISO-10303-21;\n"
    )
}

const MILLI: &str = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))";

fn bar(size: f64) -> Measure {
    let bar = cylinder("bar", (5.0 * size).into(), (8.0 * size).into()).unwrap();
    bar.measure().unwrap()
}

#[test]
fn seams_vanish_and_units_count() {
    let text = seamed(ROUND, MILLI, 0.0);
    let part = one(&text);
    let solid = part.solid.unwrap();
    assert_eq!(part.name, "bar");
    assert_eq!((solid.faces.len(), solid.edges.len()), (3, 2));
    same(&text, &bar(1.0), 1e-12, "millimetres");
    let centi = MILLI.replace("MILLI", "CENTI");
    same(
        &seamed(ROUND, &centi, 0.0),
        &bar(10.0),
        1e-12,
        "centimetres",
    );
    let inch = "(CONVERSION_BASED_UNIT('INCH',#90)LENGTH_UNIT()NAMED_UNIT(#92));\n\
        #90=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#91);\n\
        #91=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
        #92=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)";
    same(&seamed(ROUND, inch, 0.0), &bar(25.4), 1e-12, "inches");
}

#[test]
fn imprecise_corners_do_not_move_the_surfaces() {
    same(&seamed(ROUND, MILLI, 1e-5), &bar(1.0), 1e-12, "imprecise");
}

#[test]
fn weighted_surfaces_are_exact() {
    let text = seamed(&weighted(), MILLI, 0.0);
    same(&text, &bar(1.0), 1e-9, "weighted");
    let solid = one(&text).solid.unwrap();
    let again = solid.to_step().unwrap();
    assert!(again.contains("RATIONAL_B_SPLINE_SURFACE"));
    same(&again, &solid.measure().unwrap(), 1e-9, "written again");
}

/// Some programs turn the loops of a face the wrong way around. On a torus both ways
/// enclose something, and the sense of the face decides.
#[test]
fn loops_the_wrong_way_around_a_torus() {
    let solid = build("half_torus", &Var::parameters(&[15.0, 5.0, 20.0])).unwrap();
    let text = solid.to_step().unwrap();
    let find = |what: &str, text: &str| -> String {
        let line = text.lines().find(|l| l.contains(what)).unwrap();
        line.split('=').next().unwrap().trim().to_string()
    };
    let torus = find("TOROIDAL_SURFACE", &text);
    let face = |l: &&str| l.contains("ADVANCED_FACE") && l.contains(&format!("{torus},"));
    let face = text.lines().find(face).unwrap();
    let bounds = &face[face.find("(#").unwrap() + 1..];
    let mut turned = text.clone();
    for id in bounds[..bounds.find(')').unwrap()].split(',') {
        let line = |l: &&str| l.split('=').next().unwrap().trim() == id.trim();
        let line = text.lines().find(line).unwrap();
        assert!(line.contains(".T."));
        turned = turned.replace(line, &line.replace(".T.", ".F."));
    }
    assert_ne!(turned, text);
    same(&turned, &solid.measure().unwrap(), 1e-8, "turned loops");
}

#[test]
fn read_parts_can_be_cut() {
    let still = |s: &Solid, by: [f64; 3]| s.moved([1.0, 0.0, 0.0], 0.0.into(), by.map(Var::from));
    let part = one(&seamed(ROUND, MILLI, 0.0));
    let bar = still(&part.solid.unwrap(), part.place.value().shift);
    let radius = Var::parameters(&[2.0]).remove(0);
    let drill = cylinder("drill", radius, 20.0.into()).unwrap();
    let tube = boolean(&bar, &still(&drill, [0.0, 0.0, -5.0]), Op::Difference).unwrap();
    let volume = tube.measure().unwrap().volume;
    close(volume.value, PI * 21.0 * 8.0, 1e-12, "tube");
    close(volume.gradient[0].unwrap(), -PI * 4.0 * 8.0, 1e-12, "rate");
}

/// A square plate with a square hole, all of whose faces are given by their corners. Its
/// top is in two halves, and one corner is there twice with a facet of no area between.
fn facets(plain: bool) -> String {
    let mut text = "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n".to_string();
    let corner = |k: usize| {
        let (size, z) = ([4.0, 1.0][k / 8], [0.0, 2.0][k / 4 % 2]);
        let [x, y] = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]][k % 4];
        [size * x, size * y, z]
    };
    for k in 0..16 {
        let [x, y, z] = corner(k);
        text += &format!("#{}=CARTESIAN_POINT('',({x:?},{y:?},{z:?}));\n", k + 1);
    }
    text += "#17=CARTESIAN_POINT('',(4.,-4.000000000000001,2.));\n";
    let mut faces: Vec<(Vec<Vec<usize>>, [f64; 3])> = vec![
        (vec![vec![3, 2, 1, 0], vec![8, 9, 10, 11]], [0.0, 0.0, -1.0]),
        (vec![vec![4, 5, 13, 12, 15, 7]], [0.0, 0.0, 1.0]),
        (vec![vec![16, 6, 7, 15, 14, 13]], [0.0, 0.0, 1.0]),
        (vec![vec![5, 16, 13]], [0.0, 0.0, 1.0]),
    ];
    for i in 0..4 {
        let j = (i + 1) % 4;
        let out = [[0.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]][i];
        faces.push((vec![vec![i, j, j + 4, i + 4]], [out[0], out[1], 0.0]));
        faces.push((
            vec![vec![j + 8, i + 8, i + 12, j + 12]],
            [-out[0], -out[1], 0.0],
        ));
    }
    let mut id = 100;
    let mut put = |what: String| {
        id += 1;
        text += &format!("#{id}={what};\n");
        format!("#{id}")
    };
    let mut all = Vec::new();
    for (loops, normal) in faces {
        let mut bounds = Vec::new();
        for l in &loops {
            let points: Vec<String> = l.iter().map(|k| format!("#{}", k + 1)).collect();
            let ring = put(format!("POLY_LOOP('',({}))", points.join(",")));
            bounds.push(put(format!("FACE_BOUND('',{ring},.T.)")));
        }
        let bounds = bounds.join(",");
        all.push(if plain {
            put(format!("FACE('',({bounds}))"))
        } else {
            let [x, y, z] = normal;
            let way = put(format!("DIRECTION('',({x:?},{y:?},{z:?}))"));
            let at = put(format!(
                "AXIS2_PLACEMENT_3D('',#{},{way},$)",
                loops[0][0] + 1
            ));
            let plane = put(format!("PLANE('',{at})"));
            put(format!("FACE_SURFACE('',({bounds}),{plane},.T.)"))
        });
    }
    let shell = put(format!("CLOSED_SHELL('',({}))", all.join(",")));
    put(format!("FACETED_BREP('plate',{shell})"));
    text + "ENDSEC;\nEND-ISO-10303-21;\n"
}

#[test]
fn solids_of_facets_are_read() {
    for plain in [false, true] {
        let text = facets(plain);
        let solid = one(&text).solid.unwrap();
        assert_eq!((solid.faces.len(), solid.euler()), (10, 0));
        let m = solid.measure().unwrap();
        close(m.volume.value, 120.0, 1e-13, "volume");
        close(m.area.value, 200.0, 1e-13, "area");
        // Without its first face it encloses nothing.
        let from = text.find("CLOSED_SHELL('',(").unwrap() + 17;
        let next = from + text[from..].find(',').unwrap() + 1;
        let open = text[..from].to_string() + &text[next..];
        assert!(one(&open).solid.is_err());
    }
}

#[test]
fn listing_gives_what_reading_gives() {
    let text = seamed(ROUND, MILLI, 0.0);
    let [listed] = &list_step(&text).unwrap()[..] else {
        panic!("one solid");
    };
    assert_eq!(listed.name, "bar");
    let (solid, _) = read_solid(&listed.text, listed.solid, listed.units).unwrap();
    close(
        solid.measure().unwrap().volume.value,
        200.0 * PI,
        1e-12,
        "alone",
    );
}

#[test]
fn broken_files_are_refused() {
    let text = seamed(ROUND, MILLI, 0.0);
    for (from, to) in [
        ("#63=ADVANCED_FACE", "#64=ADVANCED_FACE"),
        ("(#61,#62,#63)", "(#61,#62)"),
        ("#51,.T.", "#52,.T."),
        ("CIRCLE('',#14,5.)", "CIRCLE('',#14,4.)"),
        ("('',#13,5.);\n#52", "('',#13,-5.);\n#52"),
    ] {
        assert!(text.contains(from), "{from}");
        let part = one(&text.replacen(from, to, 1));
        assert!(part.solid.is_err(), "{to}");
    }
    assert!(read_step("solid x").is_err());
    assert!(read_step("").is_err());
}

/// Files repeat a corner under another number, list lines from a corner to itself, and
/// have faces of no width between two edges that lie on each other.
#[test]
fn what_has_no_size_is_left_out() {
    let text = seamed(ROUND, MILLI, 0.0);
    let change = |all: &[(&str, &str)]| {
        let mut out = text.clone();
        for (from, to) in all {
            assert!(out.contains(from), "{from}");
            out = out.replacen(from, to, 1);
        }
        out
    };
    let corner = change(&[(
        "#23=EDGE_CURVE('',#3,",
        "#10=VERTEX_POINT('',#9);\n#9=CARTESIAN_POINT('',(5.,0.,0.));\n#23=EDGE_CURVE('',#10,",
    )]);
    let line = change(&[
        ("#23=", "#24=EDGE_CURVE('',#3,#3,#8,.T.);\n#23="),
        (
            "#31=",
            "#37=ORIENTED_EDGE('',*,*,#24,.T.);\n#38=ORIENTED_EDGE('',*,*,#24,.F.);\n#31=",
        ),
        ("(#31,#32", "(#31,#37,#32"),
        ("(#35)", "(#35,#38)"),
    ]);
    let face = change(&[
        ("#23=", "#24=EDGE_CURVE('',#3,#3,#15,.T.);\n#23="),
        (
            "#31=",
            "#37=ORIENTED_EDGE('',*,*,#24,.T.);\n#38=ORIENTED_EDGE('',*,*,#24,.F.);\n#31=",
        ),
        (
            "#42=EDGE_LOOP('',(#35))",
            "#42=EDGE_LOOP('',(#38));\n#47=EDGE_LOOP('',(#35));\n#48=EDGE_LOOP('',(#37))",
        ),
        (
            "#44=",
            "#49=FACE_BOUND('',#47,.T.);\n#50=FACE_BOUND('',#48,.T.);\n#44=",
        ),
        ("#61=", "#64=ADVANCED_FACE('',(#49,#50),#52,.T.);\n#61="),
        ("(#61,", "(#64,#61,"),
    ]);
    for (text, what) in [(corner, "corner"), (line, "line"), (face, "face")] {
        same(&text, &bar(1.0), 1e-12, what);
        assert_eq!(one(&text).solid.unwrap().faces.len(), 3, "{what}");
    }
}

/// A block with a small round edge that ends 0.012 rad before it is level with the top.
/// The top is then put so much too high that it passes over the round edge.
#[test]
fn faces_that_pass_each_other_almost_flat_meet_where_the_file_says() {
    let (r, short) = (0.05_f64, 0.012_f64);
    let [x, y] = [9.95 + r * short.sin(), 1.95 + r * short.cos()];
    let side = |x: f64, y: f64, arc: Option<[f64; 2]>| Side {
        start: [x.into(), y.into()],
        arc: arc.map(|c| (c.map(Var::from), true)),
        spline: None,
    };
    let ring = vec![
        side(0.0, 0.0, None),
        side(10.0, 0.0, None),
        side(10.0, 1.95, Some([9.95, 1.95])),
        side(x, y, None),
        side(0.0, y, None),
    ];
    let along = [0.0, 0.0, 3.0].map(Var::from);
    let block = extrude("block", &Frame::ground(), &[ring], &along).unwrap();
    let text = block.to_step().unwrap();
    // The origin of the plane that faces along y.
    let line = |id: &str| {
        text.lines()
            .find(|l| l.starts_with(&format!("{id}=")))
            .unwrap()
    };
    let links = |l: &str| -> Vec<String> {
        let parts = l.split(['(', ')', ',']).filter(|p| p.starts_with('#'));
        parts.skip(1).map(|p| p.to_string()).collect()
    };
    let numbers = |l: &str| -> Vec<f64> {
        let list = &l[l.rfind('(').unwrap() + 1..l.find("))").unwrap()];
        list.split(',').map(|n| n.trim().parse().unwrap()).collect()
    };
    let planes = text.lines().filter(|l| l.contains("=PLANE("));
    let origins: Vec<&str> = planes
        .map(|l| line(&links(l)[0]))
        .filter(|axes| numbers(line(&links(axes)[1]))[1].abs() > 0.9)
        .map(|axes| line(&links(axes)[0]))
        .filter(|at| numbers(at)[1] > 1.0)
        .collect();
    let [top] = origins[..] else {
        panic!("one top");
    };
    let raised = text.replace(
        top,
        &top.replace(&format!("{y:.17E}"), &format!("{:.17E}", 2.0 + 1e-6)),
    );
    assert_ne!(raised, text);
    let solid = one(&raised).solid.unwrap();
    assert_eq!((solid.faces.len(), solid.euler()), (7, 2));
    assert!(solid.fit <= 1e-6);
    same(&raised, &block.measure().unwrap(), 4e-6, "raised");
}
