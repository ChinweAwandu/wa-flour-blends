# Stage 7: software and release

Stage 7 turns the analysis into something another person can install, rerun, check and cite.

## What was added

| Piece | File | What it does |
|---|---|---|
| One command | `src/flourblend/reproduce.py` | Runs every stage in order as its own process, stops at the first failure, and checks that all 10 figures were rewritten. `--quick` uses 20 Monte Carlo draws instead of 500. |
| Checked downloads | `src/flourblend/download.py` | On a fresh clone, each raw file must match the SHA-256 recorded in `data/raw/SOURCES.json`, or the download stops and names the replaced source. `--force` records a new file on purpose. |
| Pinned environment | `requirements-lock.txt` | Exact versions of every direct dependency, with Python 3.13.18. Streamlit added for the app. |
| Tests | `tests/` | 8 files; new in this stage: `test_download.py` (the checksum rule) and `test_app.py` (the app runs and agrees with Stage 4). |
| Continuous integration | `.github/workflows/ci.yml` | On every push and pull request: install the locked versions, download and check the sources (cached), `reproduce --quick`, `pytest`, keep the figures. |
| App | `app/streamlit_app.py` | The blend explorer (below). |
| Licence | `LICENSE` | MIT for code and documentation, with a note that the data keep their own terms. |
| Citation | `CITATION.cff` | Read by GitHub ("Cite this repository") and by Zenodo when a release is archived. |
| Release guide | `docs/release.md` | The steps only Chinwe can do: create the repository, push, switch on Zenodo, release. |

The layout asked for in the brief (`src`, `tests`, `data/raw`, `data/processed`, `app`, `reports`) is the
repository's layout; `data/reference` holds the small hand-written tables and `docs` the decisions files.

## Proof that it reproduces

The test that matters most for a reproducibility claim is a rebuild from nothing, so I ran one:

1. a fresh copy of the repository with only what git tracks (no processed tables, no figures);
2. a new virtual environment with nothing but `requirements-lock.txt` and the package;
3. `python -m flourblend.reproduce --quick`: 170 s on two cores;
4. every table compared with the published one.

All 42 deterministic tables (Stages 1 to 6) came out **identical**, cell for cell. The quick run's 20
Monte Carlo draws were identical to the first 20 of the published 500, because every draw has its own seed
(`SEED`, draw number). The tests passed in the fresh environment too.

The raw files in that run were copied from the original download rather than fetched again, so it did not
test FAO's server. The checksum rule covers that case: a fresh download either has the same bytes or stops.

## The app

The explorer is a front end on the analysis code, not a second implementation: it calls
`flourblend.uncertainty.trace_front` and `flourblend.optimise.winner_at`, the same functions the stages use.
That is why it can be tested against the analysis. With equal priorities and the full 30-point grid it must
return Stage 4's blend B (+195% protein quality, +246% fibre, phytate index 0.64), and `test_app.py` checks
that. It also warns when a chosen blend sits on the phytate cap, because Stage 6 showed such a blend keeps the
cap in only about half of plausible compositions.

Excluded flours are handled by setting their cap to 0, not by deleting them, so the model's structure never
changes between runs. The front is cached per setting, so moving only the priority sliders is instant.

## Decisions made without asking (defaults)

1. **Version 0.9.0 now, 1.0.0 with the report.** A DOI should point to the version that the write-up
   describes, so the archived release waits for Stage 8.
2. **CITATION.cff only, no `.zenodo.json`.** Zenodo reads `CITATION.cff`; two metadata files would drift apart.
3. **Raw and processed data stay out of git.** FAO's terms (research and non-commercial use with
   acknowledgement) are narrower than MIT. CI downloads and checks them instead. Figures are committed so the
   README and report can show them; they carry the same condition, stated in `LICENSE`.
4. **CI runs the quick Monte Carlo.** The full 500-draw run takes about 20 minutes on two cores; 20 draws
   test the same code paths. The full run stays one command away.
5. **The dissertation's measured values are committed** (`data/reference/dissertation_*.csv`) so Stage 5
   runs without the thesis file. Remove them before the repository goes public if the dissertation is under
   embargo.

## Not done here, and why

- **Push to GitHub and the Zenodo DOI.** Both need Chinwe's own accounts. There is no repository under
  github.com/ChinweAwandu yet, and this session has no access to her account. `docs/release.md` lists the
  steps; they take about ten minutes.
- **The workflow file is at `ci/ci.yml` on the Mac copy.** The tools that copy files to the Mac may not write
  inside `.github`; `docs/release.md` step 2 moves it into `.github/workflows/` with one `git mv`.
- **CI has not run on GitHub yet.** The workflow file is checked by running the same commands in a clean
  environment, but its first real run happens on the first push. If FAO's server refuses GitHub's machines,
  the download step will say so; the fix would be to attach the raw files to a private release or cache them
  once by hand.

## Questions to be ready for

- *How do you know someone else gets your numbers?* A rebuild from an empty environment produced identical
  tables, and the download refuses files whose fingerprint differs from the one recorded.
- *Why not commit the data and be done?* The licence would then promise more than FAO allows. Code that
  fetches and checks the exact file gives the same certainty without that problem.
- *Why a lock file and not a Docker image?* For a pure-Python project with a few dependencies, exact versions
  are enough and far easier for a reader to inspect; the clean-environment rebuild shows they are sufficient.
