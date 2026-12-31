# Certificate format and conditions checked by `verify2.cpp`

Notation as in the paper (Sections 3 and 4): cutoff c = 0.775, lower end c0 = 0.104, theta0 = 0.8, p = (0,1), and
N_w^mu = |w11|^2 + |w22|^2 + |w12|^2/mu + mu |w21|^2 = 2 cosh d(q, wq) with q at height sqrt(mu) on the vertical axis; N_w = N_w^1.

## Regions (`regions.txt`)
Options B (case B), ft / gt (trace chart for f / g), gs (sign of theta_g).

    A1,A2  B=0 ft=0 gt=0 gs=+1/-1   theta0 <= theta_f <= |theta_g|
    A3,A4  B=0 ft=1 gt=0 gs=+1/-1   theta_f <= theta0 <= |theta_g|
    A5     B=0 ft=1 gt=1            theta_f, |theta_g| <= theta0, Re a >= Re b
    B1,B2  B=1 ft=0 gt=0 gs=+1/-1   |theta_g| >= theta0
    B3     B=1 ft=0 gt=1            |theta_g| <= theta0

Coordinates x0..x6:

    ft=0: x0+i x1 = u = (l_f+i theta_f)/2, x6 = r_f   (case B: letter F = f^(1/2), x0+i x1 = u/2, x6 = 0)
    ft=1: x0+i x1 = a = tr(f)/2, x6 = log|f12|
    gt=0: x2+i x3 = v = (l_g+i theta_g)/2, x4+i x5 = r_g + i phi
    gt=1: x2+i x3 = b = tr(g)/2, x4+i x5 = log g21

The function `rootcheck` compares the starting box with the bounds of Lemma 3.1 of the paper.

## Rows (functions that are >= 0 at every minimal triple with parameters in the box)
N_ref = N_f in case A, N_FF in case B. Letters: 0 = f (case B: F), 1 = its inverse, 2 = g, 3 = its inverse.

    D0  2cosh c - N_ref        D1  N_ref - 2cosh c0       D2  N_ref - N_g        D3  N_g - N_ref (case A)
    D4  |f12|^2-|f21|^2 (ft=1) D5  |g21|^2-|g12|^2 (gt=1) D6  gs*x3 - x1 (A1, A2), Re a - Re b (A5)
    W   N_w^mu - N_ref.  mu=1, case A: w is not 1.  mu>1: case A, w does not commute with f, mu <= (|f12|/|f21|)^2 on the box.
        mu<1, and every W row in case B: w does not commute with g, mu >= (|g12|/|g21|)^2 on the box.
    H   N of F^-+1 g^k F^+-1, minus N_ref (case B, k != 0)
    G   N of g^k, minus N_g (case B, k != 0)
    E   real or imaginary part of an entry of w -+ 1 (case A) or of [w,g] - 1 (case B), with either sign; allowed if sup(N_w - N_ref) < 0 on the box

"w is not 1" and "w does not commute with x" are certified numerically on the box or by Lemma 4.2 of the paper; w may be replaced by its root.
In case B every word of type W and E must have maximal F-syllables of even length.

## Stream
Header `M` (case, c, c0) and `V` (chart). Then for every task: `T` id and box (14 doubles), followed by a depth-first traversal of the tree:

    N  definition of a word            K  exclusion: rows with multipliers, sup of the combination < 0
    C  contraction of faces            S  bisection of a coordinate at the midpoint
    X  surviving box                   O  open leaf (upper trees only)
    !  search gave up on the task      Z  end of the task

`Q` ends the stream. The verifier writes to the log `OK id nodes n kills k survivors s`, preceded by one line `SURVIVOR id lo hi ...` for each surviving box,
or `ABORTED id`. On any violated condition it stops with exit code 2 and does not accept the task.
