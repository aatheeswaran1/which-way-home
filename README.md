# Which Way Home

You're lost somewhere in the universe. Read the sky, follow real landmarks, and find your way back to Earth.

**Play:** https://whichwayhome.thisisaathi.space

A browser game built with three.js for GitHub Game Off 2026. The stars and galaxies are real: nearby stars come from the HYG catalogue, nearby galaxies from the 2MASS Redshift Survey, and the large-scale cosmic web beyond them is procedural. Redshift is part of the puzzle.

## Run locally

No build step. Open `index.html` in a browser, or serve the folder:

```sh
python3 -m http.server
```

## Rebuilding the data

`stars.js` and `galaxies.js` are generated from the raw catalogues, which aren't in the repo (24MB):

- HYG v4.0: `hygdata_v40.csv.gz` from https://github.com/astronexus/HYG-Database
- 2MRS v2.4: `2mrs_1175_done.dat` from http://tdc-www.harvard.edu/2mrs/

```sh
python3 tools/build_stars.py data/hygdata_v40.csv.gz > stars.js
python3 tools/build_galaxies.py data/2mrs_1175_done.dat > galaxies.js
```

## Credits

- Star data: HYG Database v4.0 by astronexus, [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
- Galaxy data: 2MASS Redshift Survey, Huchra et al. 2012, ApJS 199, 26.
- Rendering: [three.js](https://threejs.org/).
