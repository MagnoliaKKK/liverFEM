# Shared inputs and tools

| File | Content |
|---|---|
| `mesh.node`, `mesh.ele` | Liver tetrahedral mesh (4,403 nodes, 20,061 tets) exported by TetgenFEM. Node order = GB-cFEM canonical vertex index |
| `anchors.txt` | Fixed nodes (0-based): first 10% along the longest principal axis |
| `load_dir.txt` | Load direction for Exp. 1 (shortest principal axis) |
| `lumped_mass.txt`, `mass_rho200.txt`, `lumped_mass_rho1000.txt` | Lumped nodal masses for density 1, 200, 1000 |
| `liver_unified.veg`, `liver_unified.fixed.bou` | Same mesh and anchors for VegaFEM |
| `prepare_inputs.py` | Regenerates the files above from `TetgenFEM/out/tetgenfem_exports/latest.*` |
| `vega_unified.cpp`, `build_vega.sh` | Headless VegaFEM runner (corotational linear FEM, static or implicit Euler) |
| `xpbd_scene.json` | Scene for the XPBD runner (FEM-based XPBD) |
| `common.sh`, `mesh.py` | Helpers used by the run and analysis scripts |
