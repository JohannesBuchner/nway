Command line arguments
======================

Program Arguments
-----------------

#. ``python ../nway.py --help`` ... display help page

.. literalinclude:: logs/help

#. ``python ../nway.py catalogue1 catalogues ...`` ... input catalogues
   as FITS files.

#. ``python ../nway.py --out`` ... Output file name (also a FITS file).

#. ``python ../nway.py --radius`` This radius (in degrees) is used to
   discard distant pairs. Always choose a value that is much larger than
   the largest positional uncertainty, then this value will not change
   the results. Smaller values make the code run faster and use less
   memory by reducing the number of combinations to explore.

#. ``python ../nway.py --prior-completeness 1`` ... set expected
   matching completeness (default: 1)

#. ``python ../nway.py --local-density CATALOGUE MAP`` ... use a HEALPix
   FITS density map for a counterpart catalogue when computing association
   priors. Repeat the option to supply maps for several counterpart
   catalogues.

#. ``python ../nway.py --mag MAGCOLUMN MAGFILE`` ... name of
   <table>:<column> for magnitude biasing, and file name for magnitude
   histogram (use auto for auto-computation within mag-radius). Example:
   ``--mag OPT:MAG auto --mag IRAC:mag_irac1 irac_histogram.txt``

#. ``python ../nway.py --mag-radius`` ... If set, and a auto prior is
   defined, then the selected sources are taken from within this radius
   of the primary sources (in arc seconds). If not set (recommended),
   the Bayesian posterior from distance matching is used, which
   incorporates positional errors.

#. ``python ../nway.py --min-prob`` ... only retain associations in the
   output catalogue exceeding this ``p_i`` value. Recommended: 0.1.

#. ``python ../nway.py --acceptable-prob`` ... affects the flagging of
   secondary solutions (``match_flag`` column). If the secondary is
   within this difference (default: 0.005), it is marked as a secondary
   solution.

Local source density
--------------------

By default, nway estimates one uniform source density per catalogue
from the number of sources and ``SKYAREA``. With ``--local-density``,
nway reads the map pixel containing each primary source and converts
its density to an equivalent source count over the full sky for the
association prior. At the same completeness, a higher local density
gives a lower prior for an association. Catalogues without a map and
positions that fall on a HEALPix ``UNSEEN`` pixel use the uniform density.

The first argument is the name of the counterpart table in its FITS
header (``EXTNAME``). The second argument is the path to its density
map. The map must contain non-negative densities in sources per
steradian (``sr-1``) or a convertible unit. When the unit is omitted,
nway assumes sources per steradian. Both ``RING`` and ``NESTED`` orderings
are supported. Set ``COORDSYS`` to ``C`` for equatorial coordinates or
``G`` for Galactic coordinates. The default is equatorial.

To build a map for the COSMOS optical catalogue and use it in a match,
run these commands in the ``doc/`` folder::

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

Input file specifications and units
-----------------------------------

#. Each catalogue needs to be a FITS file. The second extension should
   be the table (first extension is a header).

#. The data table needs to have a extension name.

#. The header of the data table needs the keyword ``SKYAREA``, which
   specifies the area covered by the catalogue in **square degrees**.

#. Each catalogue needs to have a column RA and DEC **in degrees**. To
   make your life easier, Nway tries to be a bit fuzzy and detect the
   columns named RA_something etc.

#. The primary catalogue needs to have a ID column. To make your life
   easier, Nway tries to be a bit fuzzy and detect the columns named
   ID_something etc.

#. Positional error columns, if used, need to be **in arcseconds**.

Example catalogues are provided in the ``doc/`` directory:
COSMOS_IRAC.fits, COSMOS_OPTICAL.fits and COSMOS_XMM.fits.
