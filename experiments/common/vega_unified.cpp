// Headless VegaFEM runner for the unified Exp1 comparison (CLFEM + implicit backward Euler).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <chrono>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <vegafem/volumetricMeshLoader.h>
#include <vegafem/generateMassMatrix.h>
#include <vegafem/corotationalLinearFEM.h>
#include <vegafem/corotationalLinearFEMStencilForceModel.h>
#include <vegafem/forceModelAssembler.h>
#include <vegafem/implicitBackwardEulerSparse.h>
#include <vegafem/sparseMatrix.h>

using namespace vegafem;
static std::vector<double> parseList(const char *s) {
  std::vector<double> v; std::stringstream ss(s); std::string t;
  while (std::getline(ss, t, ',')) v.push_back(atof(t.c_str()));
  return v;
}

int main(int argc, char **argv) {
  std::string veg, anchorsPath, massPath, outDir, dirPath;
  std::vector<double> accels, iters;
  int settle = 60, ramp = 120, hold = 300, threads = 8, useStatic = 0;
  double dt = 0.01, dampM = 10.0, dampK = 0.01, eps = 1e-6;
  for (int i = 1; i + 1 < argc; i += 2) {
    std::string k = argv[i]; const char *v = argv[i + 1];
    if (k == "--veg") veg = v; else if (k == "--anchors") anchorsPath = v; else if (k == "--mass") massPath = v;
    else if (k == "--dir") dirPath = v; else if (k == "--out") outDir = v;
    else if (k == "--accels") accels = parseList(v); else if (k == "--iters") iters = parseList(v);
    else if (k == "--settle") settle = atoi(v); else if (k == "--ramp") ramp = atoi(v); else if (k == "--hold") hold = atoi(v);
    else if (k == "--dt") dt = atof(v); else if (k == "--threads") threads = atoi(v); else if (k == "--eps") eps = atof(v); else if (k == "--dampM") dampM = atof(v); else if (k == "--static") useStatic = atoi(v); else if (k == "--dampK") dampK = atof(v);
  }
  VolumetricMesh *mesh = VolumetricMeshLoader::load(veg.c_str(), VolumetricMesh::ASCII, 0);
  if (!mesh) { fprintf(stderr, "cannot load mesh\n"); return 1; }
  int n = mesh->getNumVertices();
  SparseMatrix *M = nullptr;
  GenerateMassMatrix::computeMassMatrix(mesh, &M, true);

  std::vector<int> anchors; { std::ifstream f(anchorsPath); int a; while (f >> a) anchors.push_back(a); }
  std::sort(anchors.begin(), anchors.end());
  std::vector<int> fixedDOFs; for (int a : anchors) for (int d = 0; d < 3; ++d) fixedDOFs.push_back(3 * a + d);
  std::vector<char> isFixed(n, 0); for (int a : anchors) isFixed[a] = 1;
  std::vector<double> mass(n); { std::ifstream f(massPath); for (int i = 0; i < n; ++i) f >> mass[i]; }
  double dir[3]; { std::ifstream f(dirPath); f >> dir[0] >> dir[1] >> dir[2]; }

  CorotationalLinearFEM *clfem = new CorotationalLinearFEM(mesh);
  CorotationalLinearFEMStencilForceModel *sfm = new CorotationalLinearFEMStencilForceModel(clfem);
  sfm->SetWarp(1);
  ForceModelAssembler *fma = new ForceModelAssembler(sfm);
  ImplicitBackwardEulerSparse *ib = new ImplicitBackwardEulerSparse(3 * n, dt, M, fma, (int)fixedDOFs.size(), fixedDOFs.data(), dampM, dampK, 1, eps, threads);
  ib->UseStaticSolver(useStatic);

  std::vector<double> fext(3 * n, 0.0);
  std::ofstream summary(outDir + "/vega_summary.csv");
  summary << "accel,newton_iters,median_ms,mean_ms,unstable,drift_last60\n";
  for (double a : accels) for (double it : iters) {
    ib->ResetToRest();
    ib->SetExternalForcesToZero();
    ib->SetMaxIterations((int)it);
    ib->SetEpsilon(eps);
    std::vector<double> ms, qPrev;
    int unstable = 0; double drift = 0;
    int total = settle + ramp + hold;
    for (int s = 0; s < total; ++s) {
      double scale = 0.0;
      if (s >= settle + ramp) scale = 1.0;
      else if (s >= settle) scale = double(s - settle) / std::max(1, ramp - 1);
      for (int v = 0; v < n; ++v) for (int d = 0; d < 3; ++d) fext[3 * v + d] = isFixed[v] ? 0.0 : mass[v] * a * scale * dir[d];
      ib->SetExternalForces(fext.data());
      auto t0 = std::chrono::steady_clock::now();
      int code = ib->DoTimestep();
      double t = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
      if (code != 0) { unstable = 1; break; }
      if (s >= settle + ramp) ms.push_back(t);
      if (getenv("VEGA_TRACE") && s % 10 == 0) { const double *qq = ib->Getq(); double mx = 0; for (int i = 0; i < 3 * n; ++i) mx = std::max(mx, std::fabs(qq[i])); fprintf(stderr, "step %d scale %.2f maxq %.5f ms %.1f\n", s, scale, mx, t); }
      if (s == total - 1 - std::min(60, hold)) qPrev.assign(ib->Getq(), ib->Getq() + 3 * n);
    }
    if (!qPrev.empty()) { const double *q = ib->Getq(); for (int i = 0; i < 3 * n; ++i) drift = std::max(drift, std::fabs(q[i] - qPrev[i])); }
    std::sort(ms.begin(), ms.end());
    double med = ms.empty() ? -1 : ms[ms.size() / 2], mean = 0; for (double x : ms) mean += x; if (!ms.empty()) mean /= ms.size();
    summary << a << "," << it << "," << med << "," << mean << "," << unstable << "," << drift << "\n"; summary.flush();
    char name[256]; snprintf(name, sizeof(name), "%s/vega_it%d_a%g.csv", outDir.c_str(), (int)it, a);
    std::ofstream f(name); f.precision(9);
    const double *q = ib->Getq();
    for (int v = 0; v < n; ++v) {
      const Vec3d &p0 = mesh->getVertex(v);
      f << p0[0] + q[3 * v] << "," << p0[1] + q[3 * v + 1] << "," << p0[2] + q[3 * v + 2] << "\n";
    }
    printf("accel=%g newton=%d median=%.3f ms unstable=%d drift=%g\n", a, (int)it, med, unstable, drift); fflush(stdout);
  }
  return 0;
}
