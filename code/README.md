# Programs

Python 3. The two verifying programs use only the standard library; `finite_checks.py` also uses numpy.

- `rectangle_front_bounds.py` proves 0.588 < gamma <= 0.699511799847. Run `python rectangle_front_bounds.py`. The output is in `../data/rectangle_front_bounds.txt`.
- `corner_barrier_certificate.py` proves 1.475 <= kappa <= 1.548. Run `python corner_barrier_certificate.py lower 768 256` and `python corner_barrier_certificate.py upper 768 256`. The program reads the coefficients of the two test functions from `../data/corner_modes_lower.txt` and `../data/corner_modes_upper.txt`, and it exits with status 1 if a cell remains unproved. The outputs are in `../data/corner_barrier_certificates.txt`.
- `finite_checks.py` computes small identities exactly: the corner counts for sides 1, 3, 7, 15, 31, 63 and the front columns for m = 7, 15, 31, 63. With a file name as argument it also draws the figure of the paper. The output is in `../data/finite_checks.txt`.

In a coefficient file the first line gives the direction of the bound, the constant k and the constant tau. Each other line is `m l s h`: the mode sin(2 m theta) cos(2 pi l p) for s = 0, or sin(2 m theta) sin(2 pi l p) for s = 1, with coefficient h. In the paper nu = 2m.
