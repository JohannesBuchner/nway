.. _local-source-density:

Local source density
====================

By default, nway estimates one uniform source density per catalogue
from the number of sources and ``SKYAREA``. For a catalogue whose source
density varies across the sky, supply a HEALPix FITS map with
``--local-density CATALOGUE MAP``.

The first argument is the name of the counterpart table in its FITS
header (``EXTNAME``). The second argument is the path to its density
map. Repeat the option to supply maps for several counterpart
catalogues.

At each primary source position, nway reads the density of the
containing pixel and converts it to an equivalent source count over
the full sky for the association prior. A higher local density reduces
the prior for an association at the same completeness. Catalogues
without a map and positions that fall on a HEALPix ``UNSEEN`` pixel use
the uniform density.

Density map format
------------------

The map must contain finite, non-negative densities in sources per
steradian (``sr-1``) or a convertible unit. Mark missing values with
HEALPix ``UNSEEN``. When the unit is omitted, nway assumes sources per
steradian.

Both ``RING`` and ``NESTED`` orderings are supported. Set ``COORDSYS`` to
``C`` for equatorial ICRS coordinates or ``G`` for Galactic coordinates.
The default is equatorial. The input catalogues still need the
``SKYAREA`` header for the uniform density.

Example
----------------------------------------

Use the standalone ``example_localdensity.py`` script to build a map
from the optical catalogue. Then match the XMM catalogue to the
optical catalogue and pass the map to nway. Run these commands in the
``doc/`` folder::

    python example_localdensity.py COSMOS_OPTICAL.fits \
        --nside 512 --out opt-density.fits --plot
    python ../nway.py COSMOS_XMM.fits :pos_err COSMOS_OPTICAL.fits 0.1 \
        --radius 20 --out matches.fits --local-density OPT opt-density.fits

Here ``OPT`` is the FITS table name of ``COSMOS_OPTICAL.fits``. The example
script uses adaptive spherical kernel density estimation with a smoothing
width set by each source's tenth nearest other source by default.
``--neighbor-k`` changes that rank, which must be smaller than the number
of valid positions. ``--nside`` sets the map resolution (default: 128).
Doubling it quadruples the number of pixels. The script replaces an
existing FITS map at the path given by ``--out``. The optional ``--plot``
saves a Galactic Mollweide view as ``opt-density_map.pdf`` alongside the
FITS map.
