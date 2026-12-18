# Connectedness and loop detection in graph geodesic persistent homology

Code and numerical evidence for the manuscript by Shivam Singh, Annesha Sen and S. P. Tiwari. The accompanying paper studies connectedness and loop detection in graph geodesic persistent homology for samples of simple closed curves, including circle orderings, radius enlargement, radial noise, and numerical locality checks.

This release accompanies the 31-page manuscript. The manuscript and its Overleaf project are distributed in the companion manuscript package. [Manuscript record](manuscript_record.json) and [v1.0.3 release](https://github.com/24dr0172/Edge-budget-and-loop-closure-in-graph-geodesic-persistent-homology/releases/tag/v1.0.3).

## Reproduce from release.zip

Unzip the archive and open a terminal in the extracted `release/` directory, beside `manifest.json`. The same commands work from `final_release/` in a repository checkout. You can verify the numerical results, regenerate Tables 1–3 and compile Figures 1–6 and the Remark 1 drawing with this package alone. The companion LaTeX, paper PDF and Overleaf ZIP are only needed for the optional manuscript check.

### 1. Install the numerical dependencies

Use 64-bit Python 3.12 with `venv` and `pip`. The examples use a POSIX shell. On Ubuntu 24.04, if Python reports that `ensurepip` is unavailable, install `python3.12-venv` with your package manager and repeat the first command. On Windows use `py -3.12 -m venv ..\.geodesic-env`, activate with `..\.geodesic-env\Scripts\Activate.ps1` in PowerShell and use `python` instead of `python3`.

```sh
python3.12 -m venv ../.geodesic-env
. ../.geodesic-env/bin/activate
python3 -m pip install -r code/requirements.txt
python3 -m pip check
```

The [requirements](code/requirements.txt) pin NumPy, SciPy and Ripser. Keep the environment and generated files outside this directory. The manifest checks the file inventory as well as file contents.

### 2. Verify the archived numbers

```sh
python3 tools/verify_numbers.py
```

This runs the release integrity check, compares all 92 table values with [the reported values](tools/expected/), checks the saved diagrams, noise, winding, locality, interpolation and radius results, and replays selected seeds and batches. It also runs the finite examples and the larger circle checks. A successful run ends with `Numerical verification complete`. For the shorter integrity check alone use `python3 tools/verify_release.py`. Neither command needs TeX. Keep Python assertions enabled.

These checks use the archived evidence. To recompute the experiments, see [Regenerate and compare](#regenerate-and-compare).

### 3. Rebuild the tables and figures

```sh
python3 tools/build_tables.py
```

This writes `table1.csv`, `table2.csv`, `table3.csv` and a self-contained `tables.tex` in `../reproduced/`. The script counts rank ties from the uniform arrays for Table 1 and groups the 3,200 noise records by amplitude and rule for Table 2. For Table 3 it combines the three radius studies, using the million-sample circle results for doubling at 4,096 and 32,768 points. Tables 1 and 3 use percentages. Table 2 gives counts out of 400.

For PDFs, install [Tectonic](https://tectonic-typesetting.github.io/) or a TeX distribution with pdfLaTeX, TikZ/PGF including `arrows.meta`, Latin Modern, geometry, amsmath, amssymb and booktabs. On Ubuntu the TeX Live packages `texlive-latex-base`, `texlive-latex-recommended`, `texlive-pictures`, `texlive-fonts-recommended` and `lmodern` provide these components. Tectonic may download packages on first use.

```sh
python3 tools/build_figures.py --engine tectonic
(cd ../reproduced && tectonic tables.tex)
```

Alternatively, with pdfLaTeX run

```sh
python3 tools/build_figures.py --engine pdflatex
(cd ../reproduced && pdflatex -halt-on-error tables.tex)
```

Open `../reproduced/figures.pdf` for the six numbered figures followed by the Remark 1 drawing, one per page. The [wrapper](tools/figures.tex) supplies the two custom colours and arrow library. Open `../reproduced/tables.pdf` for the three numerical tables. These standalone PDFs reproduce the drawings and values with short labels, without the article layout or full captions.

### Optional manuscript comparison

Only in the complete companion package, run `python3 tools/verify_paper.py` with Poppler's `pdfinfo` and `pdftotext` installed. It compares the saved results, references, figures and PDF with `../main-paper/`, `../focused-overleaf/` and `../focused-overleaf.zip`. The option `--manuscript-dir /path/to/main-paper` changes the manuscript path. This step is unnecessary for standalone reproduction.

## Data map

- **Table 1.** Table 1 uses the uniform rows of the paired rank sweep. Its arrays retain the connecting rank, closure rank and largest gap for each sample, including the cosine and trough profiles. The first three sizes use 20,000 point sets per profile and the last uses 5,000. [Paired rank sweep](results/detection_rank_sweep/).
- **Appendix E.** Full diagrams for 60 clean-circle point sets at the first connected prefix, just before closure, and at closure in each ordering. The records also include the smallest connecting integer k for the two kNN rules. [Clean-circle events and counts](results/clean_closure/).
- **Table 2.** Paired radial-noise results for 400 clean point sets, four amplitudes and both kNN rules. The release also contains graph winding checks for the 258 graphs at amplitude 0.01 that met the half-lifetime cutoff. [Paired results](results/radial_noise_knn.csv) and [winding checks](results/radial_noise_winding.csv).
- **Table 3 and Appendix D.** Circle misses are calculated from the consecutive chords. The entries at α = 2 for n = 4,096 and 32,768 each come from one million circle point sets. The ellipse and peanut entries use the consecutive-chord proxy with one million samples per curve and size. Full-diagram spot checks and the exceptional-sample diagrams assess agreement with diagram emptiness. [Circle runs](results/radius_enlargement/), [larger circle runs](results/radius_enlargement_extra/), [smooth-curve batches and diagrams](results/smooth_curve_enlargement/) and [exceptional samples and interpolation checks](results/smooth_curve_checks/).
- **Appendix A.** The locality runs include the grid estimates used in Appendix D. [Locality results](results/noncircular_locality/).
- **Limitations.** At a = 0.9 and n = 512, the two rules use the same twenty samples. The first non-empty prefix came before cycle closure seven times for symmetric kNN and twice for mutual kNN. [First non-empty prefixes](results/first_nonempty/) and [paired closure diagrams](results/peanut_neck/).
- **Finite examples.** The eight-point certificate for Remark 2 is under `dense_shortcut`. The same report contains checks for Appendix B and Example 1. [Small examples](results/small_examples_verification.json), [certificate for Remark 1](results/polygon_certificate.json) and [circle reductions](results/intrinsic_circle_verification.json).
- **Figures 1–6 and Remark 1.** The [seven TikZ sources](manuscript_figures/) match the manuscript and Overleaf project. Figure 3 illustrates arc support.

Load `.npz` files with `numpy.load(path, allow_pickle=False)`. The configuration and individual studies record seeds, tolerances and sampling rules. The manifest records SHA-256 hashes for code, data, and documentation. The manuscript record and figure files are checked by name without checksums. The paper verifier also compares the TikZ sources directly with the manuscript and Overleaf copies. [Configuration](code/config.json) and [manifest](manifest.json).

## Sampling and numerical checks

### Paired sampling

Both nearest-neighbour rules use the same point sets. For each seed, all profiles share the same uniform draws. A uniform random phase $\phi$ shifts the cosine density $1 + 0.8\cos(2\pi(s-\phi))$ and centres the quarter-circle trough at $\phi + 1/2$. The trough profile has density $1/7$ inside the trough and $9/7$ outside it.

The separate full-diagram experiment used 20 new samples per profile at $n = 512$.

### Radial noise

Each point moves along its outward unit normal by a signed distance equal to the amplitude times an independent uniform draw from $[-1,1]$. Each clean sample reuses its noise draws across amplitudes. At each amplitude, both rules use the same noisy point set. The lifetime cutoff comes from the arc-length interval of the same sample without noise.

### Radius enlargement

The ellipse and peanut experiments used independent random streams and eight million point sets in total across both curves and all sample sizes. All three enlargement factors used the same point set in each trial.

At $n = 128$, the grid cutoff flagged 2 ellipse samples and 39 peanut samples. The chord proxy agreed with diagram emptiness in all [123 exceptional cases](results/smooth_curve_checks/exceptional_summary.json) and in 13,050 separate checks. The table shows how we selected the point sets for those separate checks.

| Sample size | Point sets selected per curve | Checks across both curves and all three factors |
| --- | --- | ---: |
| 128 | First 2,000 | 12,000 |
| 512 | First 150 plus 25 additional proxy misses at $\alpha = 2$ | 1,050 |

We selected the 25 additional misses per curve from the first 20,000 point sets, excluding the first 150. We tested every selected point set at all three factors.

### Arc-length interpolation

The arc-length tables use 400,001 points and linear inverse interpolation. We used trapezoidal integration for the ellipse and cumulative polyline lengths for the peanut.

For the [interpolation check](results/smooth_curve_checks/interpolation.json) at $n = 32{,}768$, we used Simpson integration and cubic inverse interpolation on reference grids of 1,600,001 and 3,200,001 points.

- Coordinate differences were below $5.4 \times 10^{-12}$ across 200,001 probe points per curve.
- On 1,000 new samples per curve, the chord lengths for the eight largest gaps in each sample agreed within $4.8 \times 10^{-12}$.
- All 6,000 classifications agreed.

Near an inflection point of the peanut, interpolation error can exceed the difference between arc length and chord length.

## Regenerate and compare

Start in the original release directory. Use a new copy for each run so you preserve the distributed files. The following example regenerates the 123 exceptional diagrams and the interpolation study.

```sh
python3 -c "import shutil; shutil.copytree('.', '../rerun')"
(cd ../rerun && python3 code/check_exceptional.py && python3 code/check_interpolation.py)
python3 tools/compare_results.py ../rerun/results
```

For the full numerical studies, run the [full study commands](code/README.md#full-study-generation) inside `../rerun/`. Allow several hours or more. Then return to the original release directory and run

```sh
python3 tools/compare_results.py ../rerun/results
python3 tools/build_tables.py --results ../rerun/results --output ../rerun-tables
```

The comparison checks the CSV, JSON and NPZ inventory, field names, row order, array shapes, types and values. Integer counts and labels must agree exactly. Floating-point comparisons use relative tolerance 1e-10 and absolute tolerance 1e-12. The comparison reports differences in script hashes and the rank sweep's elapsed seconds separately. It ignores packaging differences such as ZIP compression. A copied file can match without being regenerated. Keep the run logs to document which commands finished.

Use `verify_release.py` and `verify_numbers.py` on the pristine archive. Their checksums protect the original bytes, so rerunning generators in that directory can cause a checksum failure even when the numerical results agree. The release contains no manuscript checksums.

## AI use, citation and license

Generative-AI tools (Anthropic, OpenAI) were used for language editing and code prototyping. The authors checked the definitions, theorem statements, proofs and experimental results and take full responsibility for the manuscript.

Cite Singh, Sen and Tiwari, *Connectedness and loop detection in graph geodesic persistent homology*; see [CITATION.cff](CITATION.cff). Code is under MIT; data, figures and documentation are under CC BY 4.0. See [LICENSE](LICENSE).
