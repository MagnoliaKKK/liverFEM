# liverFEM: real-time haptic simulation for liver lesion palpation

Real-time liver palpation prototype: a group-based corotational FEM (GB-cFEM) soft-tissue solver, bimanual hand tracking
(Ultraleap Stereo IR-170) and a fingernail-mounted 1-DOF haptic device. Hidden lesions are regions of increased Young's
modulus; the contact-normal reaction force at each fingertip is mapped to the device.

This folder is the code of the third-round submission (commit `0ec96cf`) plus the experiment scripts for the revision.

## Layout

| Folder | Content |
|---|---|
| `TetgenFEM/` | The palpation system: GB-cFEM solver, contact, hand tracking, haptic output (`main.cpp`, `Group.cpp`, `Object.cpp`, `HapticInterface.cpp`), default settings in `parameters.txt`, liver model in `models/` |
| `HapticUARTCpp/` | Serial protocol to the haptic device |
| `Ultraleap/` | LeapC SDK |
| `tetgen1.6.0/`, `tetgen/` | TetGen meshing |
| `PositionBasedDynamics/` | XPBD baseline (FEM-based XPBD, `Demos/SceneLoaderDemo`) |
| `VegaFEM/` | Corotational linear FEM reference |
| `experiments/` | One folder per experiment, see `experiments/README.md` |

## Build and run the palpation system (macOS)

```
bash install_deps_mac.sh     # Homebrew dependencies, once
bash build.sh                # -> out/build/TetgenFEM
cd TetgenFEM && ../out/build/TetgenFEM
```

More detail: `QUICKSTART_MAC.md`, `README_MAC.md`.

## Haptic output path (`TetgenFEM/main.cpp`, `parameters.txt`)

Per finger: |F_contact · n| → × `agent_deviceForceGain` (3.5) → × `agent_deviceForceHardGain` (9.0) when the fingertip
proxy is in a lesion group → soft clip 100·f/(f+35) → clamp → gamma 0.7 → PWM. In lesion groups a 70 Hz, 0.15 s
vibration burst starts on contact (`haptic_tumor_vib_*`) and the slew limiter is bypassed. The interactive system also
uses a tetrahedral volume correction (`tet_volumeConstraintEnabled`, correction 0.15, 2 iterations) and 70 ligament
fixed points (soft springs to the rest position, "Custom fixed points" in `main.cpp`).

## Status of the numbers in the current manuscript

| Item | Current manuscript | Status |
|---|---|---|
| Table 6 / Fig. 8 | 3.81/3.15%, 2.09/1.74% | Reproduced exactly (`experiments/exp2_volume`) |
| Profile, Sec. III-D | mean 24.3 ms | Mean reproduced, 24.5 ms; spread larger in the rerun (SD 8.2 ms) (`experiments/exp4_performance`) |
| Table 5 / Fig. 6 | 17.9% | Matches the stored 2025-12 files; their run configuration was not recorded. Rerun: 3.5 / 4.1 / 6.5% (`experiments/exp1_displacement`) |
| Table 7 / Fig. 9 | 219.24 / 20.2 FPS | Rerun: 154.4 / 16.9 FPS; stored 2025-12 data: 197.2 / 18.5 |
| Table 7, XPBD Ref | 16.27 FPS | Originally XPBD Fast ÷ 10; measured: 17.3 FPS |
| Table 2, XPBD stiffness | 0.8 | The code sets FEM-based XPBD to E = 1,000,000 Pa (`SceneLoaderDemo.cpp`); 0.8 in the scene file is not used |
