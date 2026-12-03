"""Build a HEALPix source-density map from a FITS catalogue.

Example:
    python doc/example_localdensity.py catalogue.fits --nside 128 --out density.fits --plot
"""

import argparse
from pathlib import Path

import astropy.io.fits as fits
import healpy
import numpy
from scipy.spatial import cKDTree
import matplotlib.pyplot as plt
font = {'family' : 'serif', 'size' : '15'}
plt.rc('font', **font)



def estimate_density_map(ra, dec, nside=128, neighbor_k=10):
	"""
	Return an ICRS HEALPix map in NESTED order, in sources per steradian.

	Input coordinates are in degrees. Non-finite positions and declinations
	outside [-90, 90] are ignored. Each valid source contributes one unit to
	the integral of the map. Its smoothing width is the angular distance to
	its neighbor_k-th other source, bounded between 0.01 and 10 degrees.
	"""
	if not isinstance(nside, (int, numpy.integer)) or not healpy.isnsideok(nside, nest=True):
		raise ValueError('nside must be a positive power of two supported by HEALPix.')
	if not isinstance(neighbor_k, (int, numpy.integer)) or neighbor_k < 1:
		raise ValueError('neighbor_k must be a positive integer.')

	ra = numpy.asarray(ra, dtype=float)
	dec = numpy.asarray(dec, dtype=float)
	if ra.ndim != 1 or ra.shape != dec.shape:
		raise ValueError('RA and DEC must be one-dimensional arrays of the same shape.')
	valid = numpy.isfinite(ra) & numpy.isfinite(dec) & (numpy.abs(dec) <= 90)
	if numpy.count_nonzero(valid) <= neighbor_k:
		raise ValueError('The number of valid sources must be greater than neighbor_k.')

	vectors = healpy.ang2vec(ra[valid] % 360, dec[valid], lonlat=True)
	# Distances in the tree are chords. The extra neighbour is the source itself.
	chords, _ = cKDTree(vectors).query(vectors, k=[neighbor_k + 1])
	angles = 2 * numpy.arcsin(numpy.clip(chords[:, 0] / 2, 0, 1))
	bandwidths = numpy.clip(angles, *numpy.deg2rad([0.01, 10]))

	density = numpy.zeros(healpy.nside2npix(nside), dtype=float)
	for vector, bandwidth in zip(vectors, bandwidths):
		# Sample the spherical kernel at pixel centres, keeping its main support.
		pixels = healpy.query_disc(nside, vector, 5 * bandwidth, nest=True)
		if len(pixels) == 0:
			# An unresolved kernel may contain no pixel centre.
			density[healpy.vec2pix(nside, *vector, nest=True)] += 1
			continue

		centres = numpy.column_stack(healpy.pix2vec(nside, pixels, nest=True))
		chord_squared = numpy.sum((centres - vector)**2, axis=1)
		# For unit vectors, chord_squared equals 2 * (1 - cos(separation)).
		log_weights = -chord_squared / (2 * bandwidth**2)
		weights = numpy.exp(log_weights - log_weights.max())
		density[pixels] += weights / weights.sum()

	density /= healpy.nside2pixarea(nside)
	return density


def plot_density_map(density, filename):
	"""Save a Galactic Mollweide view of the equatorial density map."""
	import matplotlib.pyplot as plt

	positive = density[density > 0]
	norm = 'log' if positive.min() < positive.max() else None
	visible = numpy.where(density > 0, density, healpy.UNSEEN)
	healpy.mollview(visible, nest=True, coord=('C', 'G'),
		norm=norm, unit='sources / sr', title='', notext=True)
	figure = plt.gcf()
	try:
		healpy.graticule()
		figure.savefig(filename, format='pdf', bbox_inches='tight')
	finally:
		plt.close(figure)


def main():
	"""Read catalogue coordinates and write the density map to a HEALPix FITS."""
	parser = argparse.ArgumentParser(description='Write a HEALPix source-density map from a FITS catalogue.')
	parser.add_argument('catalogue', help='input FITS catalogue with coordinates in the first extension')
	parser.add_argument('--out', required=True, help='output HEALPix FITS file')
	parser.add_argument('--plot', action='store_true', help='save a Galactic Mollweide PDF alongside the FITS')
	parser.add_argument('--nside', type=int, default=128, help='HEALPix resolution (default: 128)')
	parser.add_argument('--neighbor-k', type=int, default=10, help='neighbour rank for smoothing (default: 10)')
	parser.add_argument('--ra-column', default='RA', help='column containing ICRS right ascension in degrees')
	parser.add_argument('--dec-column', default='DEC', help='column containing ICRS declination in degrees')
	args = parser.parse_args()
	output = Path(args.out)

	try:
		table = fits.getdata(args.catalogue, 1)
		density = estimate_density_map(table[args.ra_column], table[args.dec_column],
			nside=args.nside, neighbor_k=args.neighbor_k)
		healpy.write_map(args.out, density, nest=True, coord='C', dtype=numpy.float64,
			column_names=['DENSITY'], column_units=['sr-1'],
			extra_header=[('RADESYS', 'ICRS', 'Equatorial reference frame')], overwrite=True)
		if args.plot:
			plot_file = output.with_name(output.stem + '_map.pdf')
			plot_density_map(density, plot_file)
			print('Wrote Galactic density map "%s".' % plot_file)
	except (OSError, ValueError, KeyError, IndexError) as exc:
		parser.error(str(exc))


if __name__ == '__main__':
	main()
