# Corner asymptotics and central bands of the sandpile identity on rectangles

Paper: [main.pdf](paper/main.pdf)

Yitzchak Shmalo

Let u_L be the integer potential of the identity element of the sandpile group of the square grid {1,...,L-1}^2 with
wired boundary: u_L vanishes outside the grid and its Laplacian is the identity. We prove that
-u_L(i,j) / (ij log(L/max(i,j))) tends to a constant kappa when L/max(i,j) tends to infinity. Hence the corner site
topples about kappa log L times when two copies of the identity are stabilized. By hand, 4/pi < kappa <= (1+sqrt 5)/2;
two test functions, checked in integer arithmetic by computer, give 1.475 <= kappa <= 1.548. On an n x m rectangle
with n/(m+1) tending to theta, the widest run of columns with height 2 at every site has
(max(theta - 2 gamma, 0) + o(1)) m columns. Here arcosh(3)/pi <= gamma <= 1/sqrt 2 by hand, and
0.588 < gamma <= 0.699512 with computer assistance.

- `paper/main.pdf`, with source `paper/main.tex` and the figure `paper/identity.png`.
- `code/` holds the two verifying programs (Python 3, standard library only) and `finite_checks.py` (needs numpy).
  `code/README.md` gives the commands.
- `data/` holds the coefficients of the two test functions and the outputs of the programs.
