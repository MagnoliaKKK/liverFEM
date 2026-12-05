#include "ExperimentUnified.h"
#include "Simulation/Simulation.h"
#include "Simulation/SimulationModel.h"
#include "Simulation/TimeManager.h"
#include "Simulation/TimeStepController.h"
#include "Utils/Logger.h"
#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <map>
#include <vector>
#include <string>

using namespace PBD;

namespace ExpU
{
	void (*resetFunc)() = nullptr;
	DemoBase *base = nullptr;

	namespace
	{
		enum class State { Init, Start, Run, Done };
		struct Cfg
		{
			std::string out, dirPath, massPath, anchorsPath;
			std::vector<double> accels, substeps;
			int settle = 60, ramp = 120, hold = 300, lastN = 60;
		};
		struct RunRes { double accel; int sub; double medianMs, meanMs, drift; };

		Cfg s_cfg;
		bool s_enabled = false, s_loaded = false;
		State s_state = State::Init;
		size_t s_ai = 0, s_si = 0;
		int s_step = 0;
		double s_scale = 0.0, s_accel = 0.0;
		Vector3r s_dir(0, 0, 0);
		std::vector<double> s_mass;
		std::vector<int> s_anchors;
		std::vector<char> s_isAnchor;
		std::vector<double> s_ms;
		std::vector<Vector3r> s_prev;
		double s_drift = 0.0;
		std::vector<RunRes> s_res;

		std::vector<double> parseList(const std::string &s)
		{
			std::vector<double> v; std::stringstream ss(s); std::string t;
			while (std::getline(ss, t, ',')) if (!t.empty()) v.push_back(atof(t.c_str()));
			return v;
		}

		void load()
		{
			s_loaded = true;
			const char *p = getenv("XPBD_EXPU");
			if (!p) return;
			std::ifstream f(p);
			if (!f.is_open()) { LOG_ERR << "ExpU: cannot open config " << p; return; }
			std::string line;
			while (std::getline(f, line))
			{
				const size_t eq = line.find('=');
				if (eq == std::string::npos) continue;
				const std::string k = line.substr(0, eq), v = line.substr(eq + 1);
				if (k == "out") s_cfg.out = v; else if (k == "dir") s_cfg.dirPath = v; else if (k == "mass") s_cfg.massPath = v;
				else if (k == "anchors") s_cfg.anchorsPath = v; else if (k == "accels") s_cfg.accels = parseList(v);
				else if (k == "substeps") s_cfg.substeps = parseList(v);
				else if (k == "settle") s_cfg.settle = atoi(v.c_str()); else if (k == "ramp") s_cfg.ramp = atoi(v.c_str());
				else if (k == "hold") s_cfg.hold = atoi(v.c_str());
			}
			{ std::ifstream d(s_cfg.dirPath); double x, y, z; d >> x >> y >> z; s_dir = Vector3r(x, y, z); }
			{ std::ifstream m(s_cfg.massPath); double x; while (m >> x) s_mass.push_back(x); }
			{ std::ifstream a(s_cfg.anchorsPath); int x; while (a >> x) s_anchors.push_back(x); }
			s_isAnchor.assign(s_mass.size(), 0);
			for (int a : s_anchors) s_isAnchor[a] = 1;
			s_cfg.lastN = std::min(60, s_cfg.hold);
			s_enabled = !s_cfg.accels.empty() && !s_cfg.substeps.empty() && s_mass.size() > 0;
			LOG_INFO << "ExpU: enabled=" << s_enabled << " nodes=" << s_mass.size() << " anchors=" << s_anchors.size();
		}

		void applyMasses()
		{
			SimulationModel *model = Simulation::getCurrent()->getModel();
			ParticleData &pd = model->getParticles();
			TetModel *tm = model->getTetModels()[0];
			const unsigned int off = tm->getIndexOffset();
			for (size_t i = 0; i < s_mass.size(); ++i)
				pd.setMass(off + (unsigned int)i, s_isAnchor[i] ? 0.0 : s_mass[i]);
		}

		std::vector<Vector3r> snapshot()
		{
			SimulationModel *model = Simulation::getCurrent()->getModel();
			ParticleData &pd = model->getParticles();
			const unsigned int off = model->getTetModels()[0]->getIndexOffset();
			std::vector<Vector3r> r(s_mass.size());
			for (size_t i = 0; i < r.size(); ++i) r[i] = pd.getPosition(off + (unsigned int)i);
			return r;
		}

		void writeSummary()
		{
			std::ofstream f(s_cfg.out + "/xpbd_summary.csv");
			f << "accel,substeps,median_ms,mean_ms,drift_lastN\n";
			for (const auto &r : s_res) f << r.accel << "," << r.sub << "," << r.medianMs << "," << r.meanMs << "," << r.drift << "\n";
		}
	}

	bool active()
	{
		if (!s_loaded) load();
		return s_enabled && s_state != State::Done;
	}

	std::function<void(ParticleData&)> externalAccelFunc()
	{
		return [](ParticleData &pd) {
			if (!s_enabled || s_state != State::Run) return;
			const Vector3r a = s_dir * (s_accel * s_scale);
			for (unsigned int i = 0; i < pd.size(); ++i)
			{
				if (pd.getMass(i) == 0.0) continue;
				pd.getAcceleration(i) += a;
			}
		};
	}

	bool tick()
	{
		if (!active()) return false;
		Simulation *sim = Simulation::getCurrent();
		SimulationModel *model = sim->getModel();
		TimeStepController *tsc = dynamic_cast<TimeStepController*>(sim->getTimeStep());
		if (!tsc) return false;

		if (s_state == State::Init)
		{
			s_ai = 0; s_si = 0; s_state = State::Start;
		}
		if (s_state == State::Start)
		{
			if (resetFunc) resetFunc();
			Vector3r zero(0, 0, 0); sim->setVecValue<Real>(Simulation::GRAVITATION, zero.data());
			applyMasses();
			tsc->setMaxIterations(1);
			tsc->setSubSteps((unsigned int)s_cfg.substeps[s_si]);
			s_accel = s_cfg.accels[s_ai]; s_scale = 0.0; s_step = 0;
			s_ms.clear(); s_prev.clear(); s_drift = 0.0;
			s_state = State::Run;
			LOG_INFO << "ExpU: run accel=" << s_accel << " substeps=" << s_cfg.substeps[s_si];
			return true;
		}
		if (s_state == State::Run)
		{
			const int total = s_cfg.settle + s_cfg.ramp + s_cfg.hold;
			if (s_step < s_cfg.settle) s_scale = 0.0;
			else if (s_step < s_cfg.settle + s_cfg.ramp) s_scale = double(s_step - s_cfg.settle) / std::max(1, s_cfg.ramp - 1);
			else s_scale = 1.0;

			const auto t0 = std::chrono::steady_clock::now();
			tsc->step(*model);
			const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
			// Optional mass-proportional velocity damping (XPBD_EXPU_DAMP = c, same meaning as GB-cFEM dampingConst):
			// v <- v / (1 + c*dt). It changes how fast the body settles, not the static equilibrium.
			if (const char *dc = getenv("XPBD_EXPU_DAMP"))
			{
				const Real c = static_cast<Real>(atof(dc));
				const Real dt = TimeManager::getCurrent()->getTimeStepSize();
				ParticleData &pdD = model->getParticles();
				const Real f = static_cast<Real>(1.0) / (static_cast<Real>(1.0) + c * dt);
				for (unsigned int i = 0; i < pdD.size(); ++i) pdD.getVelocity(i) *= f;
			}
			if (s_step >= s_cfg.settle + s_cfg.ramp) s_ms.push_back(ms);
			if (s_step == total - 1 - s_cfg.lastN) s_prev = snapshot();
			if (getenv("XPBD_EXPU_TRACE") && s_step % 100 == 0)
			{
				ParticleData &pdT = model->getParticles();
				const unsigned int off = model->getTetModels()[0]->getIndexOffset();
				double mx = 0, vmax = 0; double cx[3] = {0,0,0};
				for (size_t i = 0; i < s_mass.size(); ++i)
				{
					const Vector3r d = pdT.getPosition(off + i) - pdT.getPosition0(off + i);
					mx = std::max(mx, d.norm()); vmax = std::max(vmax, pdT.getVelocity(off + i).norm());
					for (int k = 0; k < 3; ++k) cx[k] += d[k] / s_mass.size();
				}
				LOG_INFO << "TRACE step " << s_step << " scale " << s_scale << " maxdisp " << mx << " maxvel " << vmax << " meandisp " << cx[0] << " " << cx[1] << " " << cx[2];
			}
			++s_step;

			if (s_step >= total)
			{
				const std::vector<Vector3r> fin = snapshot();
				double drift = 0.0;
				if (!s_prev.empty()) for (size_t i = 0; i < fin.size(); ++i) for (int d = 0; d < 3; ++d) drift = std::max(drift, std::fabs(fin[i][d] - s_prev[i][d]));
				std::vector<double> sorted = s_ms; std::sort(sorted.begin(), sorted.end());
				double mean = 0; for (double x : sorted) mean += x; if (!sorted.empty()) mean /= sorted.size();
				const double med = sorted.empty() ? -1 : sorted[sorted.size() / 2];
				const int sub = (int)s_cfg.substeps[s_si];
				s_res.push_back({ s_accel, sub, med, mean, drift });
				std::ostringstream name; name << s_cfg.out << "/xpbd_sub" << sub << "_a" << s_accel << ".csv";
				std::ofstream f(name.str()); f << std::setprecision(9);
				for (const auto &p : fin) f << p[0] << "," << p[1] << "," << p[2] << "\n";
				f.close();
				writeSummary();
				LOG_INFO << "ExpU: done accel=" << s_accel << " sub=" << sub << " median=" << med << " ms drift=" << drift;

				if (++s_si >= s_cfg.substeps.size()) { s_si = 0; ++s_ai; }
				if (s_ai >= s_cfg.accels.size()) { s_state = State::Done; exit(0); }
				s_state = State::Start;
			}
			return true;
		}
		return false;
	}
}
