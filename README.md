# NDD-Epi Gene Dashboard

Static website for the NDD-Epi mechanism resource (draft v0.3): DNV-enriched NDD genes by variant type (missense, PTV), 3D missense clustering and epilepsy association. No build step: GitHub Pages serves the folder as it is.

## Files

| Path | What it is |
|---|---|
| `index.html` | The page (HTML + JavaScript; d3 7.9.0 from cdnjs, 3Dmol.js 2.5.5 from jsDelivr, loaded only when a gene with a structure is opened) |
| `genes.json` | One row per gene and variant type, exported from `NDD-Epi mechanism resource v0.3.xlsx` (QC flags and ST11 notes left out) |
| `columns.json` | Column groups, number formats and definitions |
| `baselines.json` | Epilepsy baselines for all cohorts and for the six comparable cohorts |
| `export_dashboard_data.py` | Rewrites `genes.json` and `columns.json` from a new workbook: `python export_dashboard_data.py "NDD-Epi mechanism resource v0.4.xlsx"` |
| `structures/` | 3D structures shown in the gene cards (see below) |

Preview locally with `python3 -m http.server` in this folder, then open http://localhost:8000 (opening `index.html` directly will not load the data). Link to a gene with `#SYMBOL`, e.g. `.../#HDAC5`.

## Adding 3D structures

1. Save the PyMOL sessions as `structures/pse/<GENE>_<UniProt>_<model>_<version>.pse`, e.g. `HDAC5_Q9UQL6_F1_ratio.pse`. Use one session per colouring; all sessions of a gene must hold the same coordinates.
2. Also keep one plain session per gene (the model with its original AlphaFold B-factors, e.g. `..._gray.pse`). It is not shown as a colouring, but it gives the AlphaFold-confidence (pLDDT) view and the warning shown when the cluster lies in a low-confidence region.
3. Run `python structures/convert_pse.py` with PyMOL's Python (`conda install -c conda-forge pymol-open-source`). It writes `structures/<GENE>.pdb`, `structures/<GENE>.json` and `structures/index.json`, and says which sessions it used as colourings.
4. Commit the new files.

The gene card then shows the structure with one button per colouring (session version `ratio` is labelled "3DNT ratio", `mut` "DNV positions", anything else as written), plus "DNVs in cluster" (residues and counts from `genes.json`) and "AlphaFold confidence". A session whose cartoon is a single colour with nothing highlighted is not offered as a colouring. The sessions named as colourings can be downloaded from the gene card.

## Credits

3D viewer: [3Dmol.js](https://3dmol.org) (BSD-3-Clause). Charts: [d3](https://d3js.org) (ISC). Structures: AlphaFold Protein Structure Database models (CC BY 4.0).
