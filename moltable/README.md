# MolTable

A browser-based table for chemical compound lists, in the spirit of DataWarrior.
Everything runs in the browser; no compound data is sent anywhere.

## Run it on GitHub Pages

1. Create a repository and upload the contents of this folder (keep the folder structure).
2. Open **Settings → Pages**, choose **Deploy from a branch**, pick `main` and `/ (root)`, and save.
3. After a minute the app is at `https://<your-name>.github.io/<repository>/`.

All paths are relative, so it also works in a sub-folder. `.nojekyll` is included so GitHub serves the files as they are.

### Releasing an update
Browsers and GitHub Pages cache files for a few minutes. After you change a file, bump the number in
`?v=1` on the `<link>` and `<script>` lines in `index.html` (for example to `?v=2`) so everyone gets the new version at once.

## Folder layout

| Path | Job |
|---|---|
| `index.html` | Page structure, dialogs, loading screen, and the list of scripts |
| `style.css` | All styles |
| `js/` | The application code, one file per job (see below) |
| `lib/` | Third-party libraries saved locally so the app works offline |

### The `js/` files
They are plain scripts that share one global scope, loaded in the order of their numbers.
Keep that order in `index.html`: later files use functions and variables defined in earlier ones.

| File | Job |
|---|---|
| `00-boot` | Loading screen |
| `01-theme-and-menus` | Start-up theme, header menus |
| `02-core-state` | Helpers, constants, sample set, shared state |
| `03-parse-and-load` | Reading files, calculating properties, background workers |
| `04-table-and-filters` | Filters, table and gallery, columns, detail panel |
| `05-scatter-plot` | Linked scatter plot |
| `06-query-and-similarity` | Substructure query, editor, similarity search |
| `07-scaffolds` | Scaffold search, tree, table, diversity |
| `08-analysis` | Clustering, diversity pick, matrix, PCA, statistics |
| `09-sidebar-cards` | Collapsible sidebar cards |
| `10-project-save` | Save and reopen projects |
| `11-data-quality` | Duplicates, standardise, quality summary |
| `12-charts` | Charts, chart export, PNG export |
| `13-import-export` | SDF/CSV export, file import, large files |
| `14-theme-toggle` | Light/dark button |
| `15-report` | HTML/PDF report |
| `16-structure-copy` | Copy a structure as image or Molfile |
| `17-merge-file` | Merge a second file |
| `18-session-and-undo` | Last session, undo/redo, renaming, structure edits |
| `19-rdkit` | RDKit loader for InChI/InChIKey |
| `20-privacy` | Privacy and saved-data dialog |
| `21-library` | Compound Library database |
| `22-druglikeness` | Rules, alerts, QED |
| `23-command-palette` | Command palette, shortcuts, navigation |
| `24-excel-export` | Excel export with structure images |
| `25-similarity-map` | Similarity map |
| `26-r-groups` | R-group decomposition |
| `27-column-colours` | Conditional column colours |
| `28-structure-highlighting` | Substructure and MCS highlighting |
| `29-pivot` | Pivot and group by |
| `30-sar` | SAR workflow and matched pairs |
| `31-mpo` | MPO score |
| `32-clipboard` | Copy and paste with Excel |

To add a feature, create `js/33-yourfeature.js` and add a `<script>` line for it at the end of the list in `index.html`.

## Libraries and offline use

Each library is loaded from `lib/` first, and from the jsDelivr CDN only as a backup.

| File | Library | Used for |
|---|---|---|
| `lib/openchemlib-full.js` | OpenChemLib 7.5.0 | Structures, properties, editor |
| `lib/openchemlib-core.js` | OpenChemLib 7.5.0 | Background workers |
| `lib/exceljs.min.js` | ExcelJS 4.4.0 | Excel export |
| `lib/rdkit/` | RDKit 2026.9.3 | InChI and InChIKey |

Their licences are in `lib/licenses/`.

## Run it on your own computer

Opening `index.html` directly works for most features, but browsers often block `.wasm` files and workers on `file://` pages.
For everything, serve the folder: `python3 -m http.server 8000` and open <http://localhost:8000>.

## Licence

Add your own `LICENSE` file for MolTable itself. The libraries in `lib/` keep their own licences.
