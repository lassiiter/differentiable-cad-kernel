//! STEP export, so other systems can check a solid independently.

use crate::curve::handle;
use crate::error::Result;
use crate::solid::Solid;
use crate::surface::{Kind, Net, Surface};
use crate::vec3::{along, dist, scale, P};
use std::fmt::Write;

struct Writer {
    text: String,
    next: usize,
}

impl Writer {
    fn put(&mut self, body: String) -> usize {
        self.next += 1;
        writeln!(self.text, "#{}={body};", self.next).unwrap();
        self.next
    }
    fn point(&mut self, p: &P) -> usize {
        self.put(format!("CARTESIAN_POINT('',({}))", numbers(p)))
    }
    fn direction(&mut self, d: &P) -> usize {
        self.put(format!("DIRECTION('',({}))", numbers(d)))
    }
    fn placement(&mut self, origin: &P, z: &P, x: &P) -> usize {
        let (o, z, x) = (self.point(origin), self.direction(z), self.direction(x));
        self.put(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    fn spline(&mut self, n: &Net) -> usize {
        let row = n.grid.count(0);
        let poles: Vec<usize> = n.poles.iter().map(|p| self.point(p)).collect();
        // STEP lists poles by `u` first.
        let net: Vec<String> = (0..row)
            .map(|i| {
                let column: Vec<usize> = poles[i..].iter().step_by(row).copied().collect();
                format!("({})", refs(&column))
            })
            .collect();
        let knots = [0, 1].map(|k| n.grid.breaks(k));
        let repeats = [0, 1].map(|k| {
            let count = |x: &f64| {
                n.grid.knots[k]
                    .iter()
                    .filter(|y| *y == x)
                    .count()
                    .to_string()
            };
            knots[k].iter().map(count).collect::<Vec<_>>().join(",")
        });
        self.put(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',{},{},({}),.UNSPECIFIED.,.F.,.F.,.F.,({}),({}),({}),({}),.UNSPECIFIED.)",
            n.grid.degree[0],
            n.grid.degree[1],
            net.join(","),
            repeats[0],
            repeats[1],
            numbers(&knots[0]),
            numbers(&knots[1]),
        ))
    }
    fn surface(&mut self, s: &Surface) -> usize {
        if let Some(n) = &s.net {
            return self.spline(n);
        }
        // STEP cones need a positive half-angle.
        let flip = s.kind == Kind::Cone && s.b < 0.0;
        let z = scale(&s.z, &if flip { -1.0 } else { 1.0 });
        let at = self.placement(&s.origin, &z, &s.x);
        let a = real(s.a);
        self.put(match s.kind {
            Kind::Plane => format!("PLANE('',#{at})"),
            Kind::Cylinder => format!("CYLINDRICAL_SURFACE('',#{at},{a})"),
            Kind::Cone => format!("CONICAL_SURFACE('',#{at},{a},{})", real(s.b.abs())),
            Kind::Sphere => format!("SPHERICAL_SURFACE('',#{at},{a})"),
            Kind::Spline => unreachable!("handled above"),
        })
    }
}

fn real(v: f64) -> String {
    format!("{v:.17E}")
}

fn numbers(v: &[f64]) -> String {
    v.iter().map(|x| real(*x)).collect::<Vec<_>>().join(",")
}

fn refs(ids: &[usize]) -> String {
    ids.iter()
        .map(|i| format!("#{i}"))
        .collect::<Vec<_>>()
        .join(",")
}

impl Solid {
    /// This solid as an AP214 file in millimetres. Expects one outer shell.
    pub fn to_step(&self) -> Result<String> {
        let mut w = Writer {
            text: String::new(),
            next: 0,
        };
        let vertices: Vec<usize> = self
            .vertices
            .iter()
            .map(|v| {
                let p = w.point(&v.p);
                w.put(format!("VERTEX_POINT('',#{p})"))
            })
            .collect();
        let mut edges = Vec::new();
        for (i, e) in self.edges.iter().enumerate() {
            let ts = Self::spans(e);
            let at = ts
                .iter()
                .map(|&t| self.sample(e, t))
                .collect::<Result<Vec<_>>>()?;
            let ends = e.ends.map(|v| v.map(|k| vertices[k])).unwrap_or_else(|| {
                let p = w.point(&at[0].p);
                [w.put(format!("VERTEX_POINT('',#{p})")); 2]
            });
            let mut poles = vec![w.point(&at[0].p)];
            for s in at.windows(2) {
                let k = handle(&s[0].tangent, &s[1].tangent, dist(&s[0].p, &s[1].p)) / 3.0;
                poles.push(w.point(&along(&s[0].p, k, &s[0].tangent)));
                poles.push(w.point(&along(&s[1].p, -k, &s[1].tangent)));
                poles.push(w.point(&s[1].p));
            }
            let last = ts.len() - 1;
            let repeats: Vec<_> = (0..=last)
                .map(|k| if k == 0 || k == last { "4" } else { "3" })
                .collect();
            let closed = if e.ends.is_none() { ".T." } else { ".F." };
            let curve = w.put(format!(
                "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,{closed},.F.,({}),({}),.UNSPECIFIED.)",
                refs(&poles),
                repeats.join(","),
                numbers(&ts)
            ));
            let name = self.edge_name(i);
            edges.push(w.put(format!(
                "EDGE_CURVE('{name}',#{},#{},#{curve},.T.)",
                ends[0], ends[1]
            )));
        }
        let mut faces = Vec::new();
        for f in &self.faces {
            let record = &self.surfaces[f.surface];
            let mut bounds = Vec::new();
            for l in &f.loops {
                let walk: Vec<usize> = l
                    .iter()
                    .map(|c| {
                        let way = if c.forward { ".T." } else { ".F." };
                        w.put(format!("ORIENTED_EDGE('',*,*,#{},{way})", edges[c.edge]))
                    })
                    .collect();
                let ring = w.put(format!("EDGE_LOOP('',({}))", refs(&walk)));
                bounds.push(w.put(format!("FACE_BOUND('',#{ring},.T.)")));
            }
            if bounds.is_empty() {
                let s = &record.shape;
                let p = w.point(&s.point(0.0, s.v_range().0));
                let v = w.put(format!("VERTEX_POINT('',#{p})"));
                let ring = w.put(format!("VERTEX_LOOP('',#{v})"));
                bounds.push(w.put(format!("FACE_BOUND('',#{ring},.T.)")));
            }
            let s = w.surface(&record.shape);
            let same = if f.sense > 0.0 { ".T." } else { ".F." };
            faces.push(w.put(format!(
                "ADVANCED_FACE('{}',({}),#{s},{same})",
                record.name,
                refs(&bounds)
            )));
        }
        let shell = w.put(format!("CLOSED_SHELL('',({}))", refs(&faces)));
        let solid = w.put(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let frame = w.placement(&[0.0; 3], &[0.0, 0.0, 1.0], &[1.0, 0.0, 0.0]);
        let mm = w.put("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))".into());
        let rad = w.put("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))".into());
        let sr = w.put("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())".into());
        let close = w.put(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-6),#{mm},'distance_accuracy_value','')"
        ));
        let context = w.put(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{close}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad},#{sr}))REPRESENTATION_CONTEXT('',''))"
        ));
        let shape = w.put(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{frame},#{solid}),#{context})"
        ));
        let app = w.put("APPLICATION_CONTEXT('automotive design')".into());
        w.put(format!(
            "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#{app})"
        ));
        let pc = w.put(format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
        let product = w.put(format!("PRODUCT('part','part','',(#{pc}))"));
        let formation = w.put(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
        let dc = w.put(format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
        ));
        let def = w.put(format!(
            "PRODUCT_DEFINITION('design','',#{formation},#{dc})"
        ));
        let pds = w.put(format!("PRODUCT_DEFINITION_SHAPE('','',#{def})"));
        w.put(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{shape})"));
        Ok(format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
             FILE_NAME('','',(''),(''),'solidgrad-kernel','','');\n\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));\nENDSEC;\nDATA;\n\
             {}ENDSEC;\nEND-ISO-10303-21;\n",
            w.text
        ))
    }
}
