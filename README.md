# Connectedness and loop detection in graph geodesic persistent homology

Code and numerical evidence for the manuscript by Shivam Singh, Annesha Sen and S. P. Tiwari.
[Paper 1 code and data (v1.0.3)](https://github.com/24dr0172/Edge-budget-and-loop-closure-in-graph-geodesic-persistent-homology/releases/tag/v1.0.3) · [Manuscript record](final_release/manuscript_record.json) · [Sampling and numerical checks](final_release/README.md#sampling-and-numerical-checks)

## Verify the archive

Run these commands from the repository root with Python 3.12.

```sh
python3.12 -m venv .geodesic-env
. .geodesic-env/bin/activate
python3 -m pip install -r final_release/code/requirements.txt
python3 final_release/tools/verify_release.py
```

The verifier checks the release manifest and saved numerical evidence, including selected seed replays. [Reproduction commands](final_release/code/README.md) · [Citation](CITATION.cff) · [License](LICENSE)
