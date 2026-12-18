# inDelphi — single mode (static edition)

A browser-run sister app to `../inDelphi-app`, focused on its single-site mode. No application server, Redis, or remote prediction API is required. The browser loads the exported scikit-learn 0.18.1 model and performs predictions locally.

## Run locally

From this folder run `python3 -m http.server 8000 --directory public`, then open <http://localhost:8000/>. A local web server is necessary because browsers restrict fetching model files from `file://` URLs.

## Deploy to Netlify

Connect this directory to Netlify, or deploy the `public` directory as a static site. The included `netlify.toml` sets the publish directory. No build command or serverless function is required. Usage is subject to the current Netlify free-plan limits. Configure the existing domain only after testing the deployed site.

## Reproducibility and tests

`public/model.json` is exported from the original app's trusted pickle files with `scripts/export_models.py`. The script also produces `public/reference.json` from the original reference distributions and `tests/fixtures.json` from the original Python model. Regeneration requires a compatible Python 3.6/scikit-learn 0.18.1 environment and the original project at `../inDelphi-app`. Run `python scripts/export_models.py ../inDelphi-app` from this directory.

Run the numerical comparison with `python tests/test_parity.py` after installing the Python package `quickjs`. It compares all prediction rows and summary statistics for 18 sequences, including short and seeded random sequences, across the five cell types against the original Python implementation. The fixtures include 90 combinations and check grouped and expanded outcomes. For browser integration tests, install Playwright and Chromium, run `python3 -m http.server 18765 --directory public` in one terminal, and run `python tests/test_browser.py` in another. Scientific validation and a deployed-site check are recommended before replacing the original production app.

## License and attribution

This project derives from inDelphi by David K. Gifford, Jonathan Yee-Ting Hsu, and Max Walt Shen. See [LICENSE.txt](LICENSE.txt) for the original research-use terms, including restrictions on redistribution and commercial use. Cite Shen et al., “Predictable and precise template-free editing of pathogenic mutations by CRISPR-Cas9 nuclease,” Nature (2018), doi:10.1038/s41586-018-0686-x. Plotly.js is distributed under the MIT license; its license is in `public/PLOTLY-LICENSE.txt`.
