# Data

`real/` contains one canonical copy of each matrix used in the real-world
experiments:

| File | MATLAB variable | Stored matrix size | Paper orientation |
|---|---|---:|---:|
| `pbmc3k.mat` | `data` | 13714 x 2700 | 2700 x 13714 |
| `swimmer.mat` | `data` | 1024 x 256 | 256 x 1024 |
| `att_faces.mat` | `data` | 4096 x 400 | 400 x 4096 |
| `wos.mat` | `data` | 20082 x 5736 sparse | 5736 x 20082 |

The code factors the stored orientation directly. Transposing a matrix
does not change its singular values or target factorization rank, so the
paper reports the conventional sample-by-feature orientation.

The three copies of Swimmer that existed in the original experiment
folders were verified to be exactly equal element by element before being
deduplicated.
