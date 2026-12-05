#pragma once
#include <functional>
#include "Demos/Common/DemoBase.h"
#include "Simulation/ParticleData.h"

namespace ExpU
{
	extern void (*resetFunc)();
	extern PBD::DemoBase *base;

	// Enabled when env XPBD_EXPU points to a config file. Runs the unified Exp1 comparison headlessly and exits.
	bool active();
	// Advances the state machine by one simulation step; returns true if it consumed this frame.
	bool tick();
	std::function<void(PBD::ParticleData&)> externalAccelFunc();
}
