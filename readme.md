# Michael C. Donohue's blog

Statistical methods, simulations, and R examples for Alzheimer's disease research and clinical trials.

- [Read the blog](https://mcdonohue.github.io/blog/)
- [Browse post sources](https://github.com/mcdonohue/blog/tree/main/posts/)

## Edit the site

- `index.qmd`: short introduction and post listing.
- `about.qmd`: biography and contact links.
- `software.qmd`: packages, tutorials, and companion analyses.
- `_quarto.yml`: site navigation, metadata, and theme.
- `posts/_metadata.yml`: shared HTML presentation and execution settings.
- `posts/<slug>/index.qmd`: post text, metadata, and R code.

Each post should have a title, original publication date, a concise `description`, and one or more of these categories:

- Longitudinal models
- Trial design and power
- Biomarkers and prediction
- Missing data
- R and software

Add `date-modified` when an update is published. Preserve the original `date`. Distinguish editorial updates from a fresh check of the analysis; record R and package versions when actually rerunning examples.

## Preview and build

From the repository root, with Quarto and the required R packages installed:

```sh
quarto preview --to html
quarto render --to html
```

The website is written to `docs/`. Review the rendered pages and `git diff` before committing the source and generated output through your usual GitHub Pages workflow.

Posts use `freeze: true` to reuse saved computations during project renders when frozen output is available. This does not guarantee that a clean checkout can rebuild without R packages or data. Rendering an individual computational post can execute its R code; consult its setup chunk and data-access notes first.

To refresh prose changes inside a computational post, render that post explicitly after checking its package and input requirements; `freeze: true` can otherwise reuse its previous executed document. For example:

```sh
quarto render posts/gls-mmrm-missing-data/index.qmd --to html
quarto render --to html
```

The outcome-performance post has a separate `reproduce.sh` workflow for model fits and simulations. It is not needed for routine biography, navigation, or metadata edits.

## Optional Bitbucket mirror

The original mirror workflow can still be used:

```sh
quarto render --to html --output-dir docs-bitbucket --site-url https://mdonohue.bitbucket.io
```

Copy the rendered contents of `docs-bitbucket/` into the separate Bitbucket site repository and publish through its usual workflow.
