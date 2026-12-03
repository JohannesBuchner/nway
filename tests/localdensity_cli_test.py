"""Tests for HEALPix density maps supplied to the nway command line."""

import os
from pathlib import Path
import subprocess
import sys

import astropy.io.fits as pyfits
from astropy.coordinates import SkyCoord
import healpy
import numpy

from nwaylib.fastskymatch import array2fits


def write_catalogue(directory, name, ra, dec):
	table = numpy.empty(len(ra), dtype=[('ID', 'i'), ('ra', 'f'), ('dec', 'f')])
	table['ID'] = numpy.arange(len(table))
	table['ra'] = ra
	table['dec'] = dec
	with array2fits(table, name) as hdulist:
		hdulist[1].header['SKYAREA'] = 1.0
		hdulist.writeto(directory / (name + '.fits'))


def run_nway(directory, output, *flags):
	script = Path(__file__).resolve().parents[1] / 'nway.py'
	command = [
		sys.executable, '-B', str(script), 'PRIMARY.fits', '1', 'SECONDARY.fits', '1', 'THIRD.fits', '1',
		'--out', output, '--radius', '10', '--prior-completeness', '0.8:0.9', *flags,
	]
	(directory / 'I_will_check_for_NWAY_updates_myself_thank_you').touch()
	env = dict(os.environ, MPLBACKEND='Agg')
	subprocess.run(command, cwd=directory, env=env, check=True)


def assert_association_posteriors(table, expected_densities):
	source_ids = table['PRIMARY_ID'].astype(int)
	prior = numpy.ones(len(table))
	for column, completeness, densities in zip(('SECONDARY_ID', 'THIRD_ID'), (0.8, 0.9), expected_densities):
		present = table[column] >= 0
		prior[present] *= completeness / densities[source_ids[present]]
	bayes_factor = 10**table['dist_bayesfactor_corrected'].astype(float)
	expected = 1 / (1 + (1 - prior) / (bayes_factor * prior))
	numpy.testing.assert_allclose(table['dist_post'], expected, rtol=2e-6)
	numpy.testing.assert_allclose(table['p_single'], expected, rtol=2e-6)

	weights = bayes_factor * prior
	for source_id in numpy.unique(source_ids):
		group = source_ids == source_id
		has_match = group & (table['ncat'] > 1)
		assert numpy.count_nonzero(has_match) == 3
		match_weight = weights[has_match].sum()
		numpy.testing.assert_allclose(table['p_any'][group], match_weight / weights[group].sum(), rtol=2e-6)
		numpy.testing.assert_allclose(table['p_i'][has_match], weights[has_match] / match_weight, rtol=2e-6)
		numpy.testing.assert_array_equal(table['p_i'][group & ~has_match], 0)


def test_local_density_priors(tmp_path):
	ra = numpy.array([10.2, 20.2, 30.2, 40.2])
	dec = numpy.array([2.3, -5.4, 10.5, -15.6])
	write_catalogue(tmp_path, 'PRIMARY', ra, dec)
	write_catalogue(tmp_path, 'SECONDARY', ra, dec + 6 / 3600)
	write_catalogue(tmp_path, 'THIRD', ra, dec + 7 / 3600)
	coords = SkyCoord(ra, dec, unit='deg')

	nside = 32
	npix = healpy.nside2npix(nside)
	pixels = healpy.ang2pix(nside, coords.ra.deg, coords.dec.deg, nest=True, lonlat=True)
	density = numpy.zeros(npix)
	density[pixels] = [200, 2000, 0, healpy.UNSEEN]
	healpy.write_map(tmp_path / 'equatorial.fits', density, nest=True, coord='C', column_units=['sr-1'])

	galactic = coords.galactic
	pixels = healpy.ang2pix(nside, galactic.l.deg, galactic.b.deg, lonlat=True)
	density = numpy.full(npix, healpy.UNSEEN)
	density[pixels[:3]] = numpy.array([300, 3000, 400]) / (180 / numpy.pi)**2
	healpy.write_map(tmp_path / 'galactic.fits', density, coord='G', partial=True, column_units=['deg-2'])

	run_nway(tmp_path, 'uniform.fits')
	run_nway(tmp_path, 'mixed.fits', '--local-density', 'SECONDARY', 'equatorial.fits')
	run_nway(tmp_path, 'local.fits', '--local-density', 'SECONDARY', 'equatorial.fits',
		'--local-density', 'THIRD', 'galactic.fits')

	n = len(coords)
	uniform = numpy.full(n, 4 * numpy.pi * (180 / numpy.pi)**2 * (n + 1))
	factor = 4 * numpy.pi * (n + 1) / n
	secondary = numpy.array([200 * factor, 2000 * factor, 1, uniform[-1]])
	third = numpy.array([300 * factor, 3000 * factor, 400 * factor, uniform[-1]])
	corrections = []
	runs = [
		('uniform.fits', (uniform, uniform)),
		('mixed.fits', (secondary, uniform)),
		('local.fits', (secondary, third)),
	]
	for output, densities in runs:
		with pyfits.open(tmp_path / output) as hdulist:
			table = hdulist[1].data
			assert_association_posteriors(table, densities)
			primary_only = table[table['ncat'] == 1]
			primary_only = primary_only[numpy.argsort(primary_only['PRIMARY_ID'])]
			numpy.testing.assert_array_equal(primary_only['PRIMARY_ID'], numpy.arange(n))
			corrections.append(primary_only['dist_bayesfactor_corrected'] - primary_only['dist_bayesfactor'])

	assert numpy.all(corrections[0] > 0)
	numpy.testing.assert_allclose(corrections[1], corrections[0])
	numpy.testing.assert_allclose(corrections[2] - corrections[0], numpy.log10(uniform / third), atol=2e-6)
