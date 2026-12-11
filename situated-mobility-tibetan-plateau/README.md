# From Least-Cost Paths to Stable Corridors

Code and numerical results accompanying **From Least-Cost Paths to Stable Corridors: Modelling Situated Mobility along the Eastern Rim of the Tibetan Plateau**, by Yidan Zhang and Anke Hein (School of Archaeology, University of Oxford).

The study examines river permeability, slope resistance and multi-scale corridor stability for two archaeological connections: Fujiamen–Xishanping (FJM–XSP) and Dalijiaping–Yingpanshan (DLJP–YPS). File and CSV identifiers use underscores (`FJM_XSP`, `DLJP_YPS`); `Sminus` and `Splus` denote S− and S+. The river scenarios are E0, E1000 and E5000.

## Contents

| File | Purpose |
|---|---|
| `scripts/R0_FJM_XSP.py` | Zero-penalty graph search and input quality assurance for FJM–XSP. |
| `scripts/G1_FJM_XSP.py`, `scripts/G1_DLJP_YPS.py` | Finite river-crossing-edge sensitivity models, including E0 controls. |
| `scripts/G1_Corridor_Stability.py` | Buffered overlap and corridor recurrence for the G1 scenarios. |
| `scripts/S_Corridor_Stability.py` | Buffered overlap and corridor recurrence for B0, S− and S+. |
| `scripts/verify_results.py` | Numerical consistency checks using the Python standard library. |
| `results/` | Numerical results supporting manuscript Tables 6–10. |
| `documentation/GIS_workflow.md` | GIS operations, spatial input requirements, computational methods and result definitions. |
| `documentation/scenario_parameters.csv` | AHP weights, scenario parameters, slope scores and spatial settings. |

## Data access

This repository contains code and numerical results. Spatial inputs and outputs, including cost surfaces, site and stream features, route and corridor geometries, are not distributed here. Research-generated spatial datasets may be requested from the corresponding author listed in the manuscript, subject to applicable access and licensing conditions. Third-party data and archival photographs remain subject to their respective terms. Site documentation, classification rules and AHP calculations are provided in the article and its supplementary tables.

Reproducing the spatial analyses requires the corresponding spatial inputs and a licensed ArcGIS Pro installation. Numerical checks can be performed without GIS software. Flagged river-crossing edges represent approximate intersections between movement edges and the river network, identified through fine-grid sampling. Corridor recurrence measures spatial agreement across the tested modelling scenarios.

## Running the analyses

Spatial analyses were conducted using ArcGIS Pro 3.6.2 (Esri), with Python 3.13.7 and NumPy 2.2.0 in the `arcgispro-py3` environment. ArcPy is supplied with ArcGIS Pro. The manual raster and route operations require Spatial Analyst; the corridor scripts require an ArcGIS licence supporting three-input polygon Union.

Use the ArcGIS Pro Python Command Prompt. From the repository root, the default input layout is:

```text
work/
  JAMT_Experiments/
    R_Crossing/
      FJM_XSP/input/
      DLJP_YPS/input/
  commondata/case_study.gdb/
```

Prepare the inputs and use the dataset names specified in [GIS_workflow.md](documentation/GIS_workflow.md). Alternatively, set `JAMT_EXPERIMENTS_DIR` to a separate experiment workspace and `JAMT_SOURCE_GDB` to the geodatabase containing the six ArcGIS slope-analysis routes. Use working copies of spatial datasets. The GIS scripts overwrite their own generated outputs within the experiment workspace, not the distributed CSVs in `results/`.

```bat
python scripts\R0_FJM_XSP.py
python scripts\G1_FJM_XSP.py
python scripts\G1_DLJP_YPS.py
python scripts\G1_Corridor_Stability.py
python scripts\S_Corridor_Stability.py
```

R0 provides an independent zero-penalty reference for FJM–XSP. Each G1 script calculates its own E0 control. Run the G1 corridor analysis after both G1 route scripts. For the slope corridor analysis, first prepare the six ArcGIS route features specified in the workflow.

To check the numerical results using Python 3 (no third-party libraries required):

```sh
python scripts/verify_results.py
```

## Citation and licence

Cite the accompanying article when using these materials. The software and associated documentation are licensed under the MIT License. This licence does not extend to the archived research datasets, third-party data, photographs or proprietary software.
