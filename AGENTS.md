# AGENTS.md

Personal Quarto website/blog (`_quarto.yml`, `type: website`) published via GitHub Pages. There is no CI, no test suite, and no linter configuration.

## Layout

- `posts/<YYYY-MM-DD-slug>/index.qmd`: blog posts. Shared post defaults (freeze, TOC, `echo: true`, author) live in `posts/_metadata.yml`, so don't repeat them in post front matter.
- `index.qmd` (post listing), `about.qmd`, `consulting/index.qmd`, `ai/index.qmd`: top-level pages linked from the navbar in `_quarto.yml`.
- Posts use R (most) or Python code chunks.

## Generated output (don't hand-edit)

- `docs/`: the rendered site (`output-dir: docs`), and it is committed. Regenerate it with Quarto instead of editing it.
- `_freeze/`: committed execution cache, because posts use `freeze: true`. A full project render reuses it and won't re-run post code.
- `posts/*/index_cache/`, `posts/*/index_files/`, `index_cache/`: knitr caches and figure output.
- `_site/`: stale output from an older config (last changed in 2022). It is not the publish target.

## Commands

These commands are for the user. Agents shouldn't run them (see "Done means").

- Preview the site: `quarto preview`
- Render one page and re-execute its code: `quarto render posts/<slug>/index.qmd`
- Render the whole site: `quarto render` (frozen posts aren't re-executed)

Prerequisites: Quarto, R with the packages each post loads, and Python. `_environment` sets `QUARTO_PYTHON` to a machine-specific conda env, not the local `.venv`. `pyproject.toml` and `uv.lock` are gitignored.

## Conventions

- New posts go in a new folder named `posts/YYYY-MM-DD-slug/` with an `index.qmd`. Front matter includes `title`, `date`, `categories`, and usually `draft`.
- `draft-mode: gone` is set, so `draft: true` posts are left out of the rendered site.
- `_quarto.yml` contains the site's Google Analytics ID. Don't change it unless asked.

## Figures

Keep every figure in a post visually consistent.

- One plotting library per post: ggplot2, matplotlib, or base R, never a mix, even in posts that run both R and Python. When editing a post, keep the library it already uses.
- One theme per post, set once. In ggplot2, call `theme_set()` in the setup chunk and don't add `theme_minimal()`, `theme_classic()`, and the like to individual plots. Per-plot `theme()` calls are fine for plot-specific needs such as aspect ratio, legend position, or hiding an axis. In matplotlib, set `rcParams` or the style once at the top.
- One palette per post, defined once in the setup chunk (a named vector or constants such as `my_blue`) and reused. Don't hard-code colors in individual geoms.
- The same thing gets the same color in every figure: if "Treatment" or "ANCOVA" is red in one figure, it is red in all of them. Single-series plots use the post's default line color.
- Encodings mean the same thing throughout a post: fixed linetype meanings (for example, dashed for a reference or an approximation), one style for reference lines (for example, dashed grey), and one base font size.
- When adding a figure to an existing post, match that post's style, even if it differs from newer posts. Don't restyle or modernize existing figures unless asked.
- For new posts, prefer ggplot2 in R and matplotlib's object-oriented API (`fig, ax = plt.subplots()`) in Python. Don't use seaborn.
- Use current ggplot2 syntax: `linewidth` for lines, `guides(x = "none")`, and `after_stat()`.
- Use colorblind-safe palettes (Okabe-Ito, viridis, Brewer `Set1`). When color separates groups, also vary linetype or shape, and don't rely on red/green alone.
- Label every axis, with units. Use `scales::percent` for probabilities and rates, and `expression()` for math so the notation matches the prose.
- Prefer direct labels over a legend for about four series or fewer, and drop legend titles that add nothing.
- Give every figure a `label: fig-...` and a `fig-cap` that says what the reader should notice, and reference it in the text with `@fig-...`.

## Done means

- Don't run `quarto render` or `quarto preview`, whether on a single post or the whole site, to check your work. The user re-renders posts and the site themselves. Stop after making the source edits and tell the user what to render.

- Never edit `docs/` or `_freeze/` by hand. Quarto regenerates them when the user renders.

- If you changed figures, tell the user which figures to check once they render: look for overlapping labels, clipped text, and styling that doesn't match the rest of the post.
