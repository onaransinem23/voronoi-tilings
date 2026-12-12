# Voronoi Tilings of Polyhedra

Interactive visualiser for Voronoi tilings of the Platonic and Archimedean solids. Pick a solid,
a distance (exact geodesic on the surface, spherical projection, or Euclidean restricted to the
surface) and a seed placement, then watch Lloyd relaxation evolve the tiling in 3D (trackball
camera, play button and timeline slider), with cell statistics, an energy plot and a Delaunay dual.

Plain HTML/CSS/JS + Three.js (vendored). Open `index.html` directly (works from disk) or host the
folder on GitHub Pages. Develop: `npm install`, `npm run build`, `npm test`.

See [PROJECT.md](PROJECT.md) for the mathematics, architecture and development notes.
