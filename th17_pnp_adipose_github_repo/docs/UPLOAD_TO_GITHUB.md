# Upload instructions

## Option A: push from command line

```bash
cd th17_pnp_adipose_github_repo
git init
git branch -M main
git add .
git commit -m "Initial Th17 PNP scRNA-seq pipeline release"
git remote add origin https://github.com/<username>/<repo>.git
git push -u origin main
```

## Option B: GitHub web upload

1. Create a new empty GitHub repository.
2. Upload the unzipped repository contents.
3. Do not upload files excluded by `.gitignore`.

## Enable GitHub Pages

1. Go to repository Settings.
2. Open Pages.
3. Select source: `Deploy from a branch`.
4. Branch: `main`.
5. Folder: `/docs`.
6. Save.

The landing page is `docs/index.md`.
