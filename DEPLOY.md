# GitHub Pages and local preview

The project is static. No build step, package manager, remote font, or MATLAB installation is needed for the website. The MATLAB solver remains in the repository root.

## Replace the tracked files

1. Back up any local uncommitted changes. If you have already cloned the repository, keep its hidden `.git` directory: the ZIP contains project files, not commit history.
2. Extract the ZIP. Copy its **contents** into the repository root, not into a new nested folder. Keep `docs/.nojekyll`, even if your file browser hides it.
3. Review the changes and commit them to your usual branch. The original project used `main`. Leave unrelated work alone.

## Publish

In **Settings → Pages → Build and deployment**, choose **Deploy from a branch**, then **main** and **/docs**; save the settings. If the repository is already serving **main / (root)**, that configuration also works: the new root `index.html` links and redirects to `./docs/`. The old root `index.md` and `_config.yml` are preserved for reference; the new page does not require Jekyll.

After GitHub reports a successful deployment, visit <https://huawenbo.github.io/PDE-FEM/>. A fork will have its own owner and project URL; update the demo links in the README if you change them.

## Preview locally

Open `docs/index.html` in a browser, or from the repository root run:

```sh
python -m http.server 8000 --directory docs
```

Then open <http://localhost:8000/>. The local code is not sent to a remote solver.
