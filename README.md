# s[AI]smic scanner

Code and data for the paper:

> Ariss, M., Pantoja-Rosero, B. G., Duarte, F., Klimenka, M. & Ratti, C. Seismic assessment of unreinforced masonry façades from images using macroelement-based modeling. *Communications Engineering* **4**, 155 (2025). https://doi.org/10.1038/s44172-025-00487-2

The framework estimates how unreinforced masonry façades respond to earthquakes, starting from ordinary photographs. It reconstructs a façade and its openings from images, converts the geometry into a macroelement model (piers, spandrels and nodes), and runs nonlinear pushover analyses on that model.

**Version used in the paper:** the [`v1.0` release](https://github.com/mayar-ariss/sAIsmic_scanner/releases/tag/v1.0) is the code and data as published. Later commits tidy the repository and remove machine-specific paths; they do not change the method.

## Repository layout

| Path | Contents |
|---|---|
| `polygonal_code/src/` | Image-based reconstruction in Python (structure from motion, façade segmentation, opening detection and LOD3 model building, run with FreeCAD through `LOD3_builder.sh`), and the MATLAB entry points `MAIN_1_importModel.m`, `MAIN_2_writeAnalyses.m` and `MAIN_3_processAnalyses.m` |
| `polygonal_code/cnn/` | Network definitions and data loaders for façade, opening, corner and semantic segmentation |
| `polygonal_code/utils/` | MATLAB functions to read Tremuri-format models, convert them to OpenSees, generate wall models, write analysis files and plot results; example model files (`house1.txt`, `school.txt`, `tremuri.txt`, `tremuri2.txt`) |
| `generate_adaptic_file_disc.ipynb` | Writes ADAPTIC input files from the coordinate files produced in MATLAB |
| `pushplot.m`, `pushplot_ADRS.m`, `RMS.m` | Post-processing: pushover curves, ADRS curves and drift thresholds |
| `house_images/` | Example photographs of a building |

## Requirements

- **Python** with the packages in `requirements.txt`. The code was developed with Python 3.8.
- **FreeCAD**, whose `freecadcmd` builds the LOD3 models. Set `FREECADPATH` to FreeCAD's `bin` folder before running `LOD3_builder.sh`.
- **MATLAB** for model generation and post-processing.
- **OpenSees** with the macroelement library, for the analyses written by `MAIN_2_writeAnalyses.m`. Set `analysisFolder` in `MAIN_2_writeAnalyses.m` and `MAIN_3_processAnalyses.m` to the folder that contains them.
- **ADAPTIC**, for the discretised models.

The reconstruction step follows the [LOD3_buildings](https://github.com/eesd-epfl/LOD3_buildings) pipeline. Its trained network weights and example data are in the [LOD3 dataset on Zenodo](https://doi.org/10.5281/zenodo.6651663); the segmentation code expects the weights in a `weights/` folder next to `src/` (for example `polygonal_code/weights/facade/`). Structure-from-motion input comes from [Meshroom](https://github.com/alicevision/meshroom) and the LOD2 model from [PolyFit](https://github.com/LiangliangNan/PolyFit), as described in that repository.

Paths in the scripts are relative to the folder you run them from. Wall-generation functions write their output to an `output/` folder there, creating it if needed; the post-processing scripts expect results under `results/`.

## Credits

The image-based reconstruction code in `polygonal_code/` builds on LOD3_buildings by B. G. Pantoja-Rosero et al., released under the GNU General Public License v3.0:

> Pantoja-Rosero, B. G., Achanta, R., Kozinski, M., Fua, P., Perez-Cruz, F. & Beyer, K. Generating LOD3 building models from structure-from-motion and semantic segmentation. *Automation in Construction* **141**, 104430 (2022). https://doi.org/10.1016/j.autcon.2022.104430

`polygonal_code/utils/hex_and_rgb_v1.1.1/` is a third-party colour helper with its own licence (`license.txt`).

## Citation

If you use this code, please cite the paper above. GitHub's "Cite this repository" button gives the citation from `CITATION.cff`.

## License

GNU General Public License v3.0; see [LICENSE](LICENSE).
