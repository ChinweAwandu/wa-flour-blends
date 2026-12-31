# Releasing on GitHub and Zenodo

These steps need Chinwe's own GitHub and Zenodo accounts. They take about ten minutes. The commands work in
any terminal with git (on Windows: Git Bash or PowerShell), run inside the repository folder.

## 1. Create the repository

1. Sign in at https://github.com as ChinweAwandu.
2. New repository, name `wa-flour-blends`, **no** README, licence or .gitignore (the project has them).
3. Choose Public if the dissertation values may be shown (see `LICENSE`); otherwise Private for now.

## 2. Put the CI workflow in place

GitHub only runs workflows from `.github/workflows/`. The remote tools that copied this project to the Mac
are not allowed to write inside `.github`, so the workflow is kept at `ci/ci.yml`. Move it once:

```bash
mkdir -p .github/workflows
git mv ci/ci.yml .github/workflows/ci.yml
git commit -m "Move the CI workflow into place"
```

## 3. Push

```bash
git remote add origin https://github.com/ChinweAwandu/wa-flour-blends.git
git push -u origin main
```

Then open the Actions tab: the "rebuild and test" workflow should start and turn green in about 10 minutes.

## 4. Add the repository address to CITATION.cff

```yaml
repository-code: "https://github.com/ChinweAwandu/wa-flour-blends"
```

Commit and push.

## 5. Switch on Zenodo

1. Sign in at https://zenodo.org with GitHub.
2. Account menu, GitHub: find `wa-flour-blends` and switch it on.
   (The repository must be public for Zenodo to archive it.)

## 6. Release (after Stage 8)

1. Set the version to 1.0.0 in `pyproject.toml`, `src/flourblend/__init__.py` and `CITATION.cff`; commit; push.
2. On GitHub: Releases, Draft a new release, tag `v1.0.0`, title "v1.0.0", publish.
3. Zenodo archives it within minutes and assigns a DOI (10.5281/zenodo.NNNNNNN).
4. Add the DOI to `CITATION.cff` (`doi:`) and the badge to the README:

```markdown
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.NNNNNNN.svg)](https://doi.org/10.5281/zenodo.NNNNNNN)
```

Zenodo gives two DOIs: one for this version and one "concept" DOI for all versions. Cite the version DOI in
the report and the concept DOI on a CV.
