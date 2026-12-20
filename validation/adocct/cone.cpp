// Sample a true conical face, at the same 63 interior angular stations as SolidGrad.
#include <BRepAdaptor_Surface.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <gp_Ax2.hxx>
#include <iomanip>
#include <iostream>
#include <vector>
using R = Standard_Real;
int main() {
  double base, rim, height, degrees, ox, oy, oz, yaw, tilt;
  if (!(std::cin >> base >> rim >> height >> degrees >> ox >> oy >> oz >> yaw >>
        tilt))
    return 2;
  auto &tape = R::getTape();
  R t = tilt;
  tape.setActive();
  tape.registerInput(t);
  R c = Cos(t), s = Sin(t);
  gp_Ax2 frame(gp_Pnt(ox, oy, oz), gp_Dir(0., -s, c),
               gp_Dir(std::cos(yaw), std::sin(yaw) * c, std::sin(yaw) * s));
  double sweep = degrees * M_PI / 180;
  TopoDS_Shape shape =
      degrees == 360.
          ? BRepPrimAPI_MakeCone(frame, base, rim, height).Shape()
          : BRepPrimAPI_MakeCone(frame, base, rim, height, sweep).Shape();
  std::vector<R> samples;
  for (TopExp_Explorer it(shape, TopAbs_FACE); it.More(); it.Next()) {
    BRepAdaptor_Surface surf(TopoDS::Face(it.Current()));
    if (surf.GetType() != GeomAbs_Cone)
      continue;
    for (int i = 0; i <= 2; i++)
      for (int j = 1; j < 64; j++) {
        gp_Pnt p;
        gp_Vec du, dv;
        surf.D1(sweep * j / 64., std::hypot(height, rim - base) * i / 2., p, du,
                dv);
        gp_Vec n = du.Crossed(dv).Normalized();
        samples.insert(samples.end(),
                       {p.X(), p.Y(), p.Z(), n.X(), n.Y(), n.Z()});
      }
  }
  if (samples.size() != 189 * 6)
    return 3;
  for (auto &q : samples)
    tape.registerOutput(q);
  tape.setPassive();
  if (!BRepCheck_Analyzer(shape).IsValid())
    return 4;
  std::cout << std::setprecision(17);
  for (auto &q : samples) {
    tape.clearAdjoints();
    q.setGradient(1.);
    tape.evaluate();
    std::cout << q.getValue() << " " << t.getGradient() << "\n";
  }
}
