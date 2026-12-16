# XRO analyses of the ENSO study (kept for later use)

Moved out of `jupyter/enso_study/` on 2026-12-16: they are not part of the study framework
(`docs/framework.md`). Definitions and results stay in `docs/decisions.md` ("XRO trained on the large
ensemble", "XRO trained on the hindcasts"); outputs are unchanged under the study output root
(`data/xro_le_raw`, `data/xro_le`, `data/xro_hc_raw`, `data/xro_hc`).

| Notebook | Was | Drivers (`scripts/xro/`) |
|---|---|---|
| `01_xro_le.ipynb` | `enso_study/07_xro_le.ipynb` | `extract_xro_le.py`, `xro_le.py` (L_hist vs L_obs) |
| `02_xro_hc.ipynb` | `enso_study/08_xro_hc.ipynb` | `extract_xro_hc.py`, `xro_hc.py` (L_hc) |

Run the drivers as before, from `diagnostic/`, e.g. `python scripts/xro/xro_le.py ...`.
