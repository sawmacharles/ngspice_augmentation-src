/**********
Eigenvalues of a small dense real matrix (the monodromy matrix of the
shooting PSS, or the Hessenberg matrix of its Arnoldi process) and the
classification of the Floquet multipliers.

A power iteration cannot resolve a complex-conjugate dominant pair, which
is exactly what a slow oscillation produces, so the whole spectrum is
computed.

Method, derived from the linear algebra:

 1. A Householder reflector P = I - g u u' with g = 2 / (u' u) maps a
    vector x onto a multiple of the first unit vector when u is parallel
    to x + sign(x0) |x| e1.  P A P has the eigenvalues of A, because P is its
    own inverse.  One reflector per column makes A upper Hessenberg (H).

 2. If s and t are the sum and the product of two shifts that are both
    real or conjugate, M = H H - s H + t I is real.  Its first column has
    three nonzero entries.  A reflector that maps this column onto e1,
    applied as a similarity, disturbs H only next to the diagonal; more
    reflectors of length three, one per column, restore the Hessenberg
    form.  By the implicit Q theorem this equals one QR step with both
    shifts (J. G. F. Francis, 1961).  With the eigenvalues of the last
    2 x 2 block as shifts the last subdiagonal entries go to zero.

 3. A subdiagonal entry that is negligible next to its diagonal
    neighbours splits the problem.  Blocks of size one and two are solved
    directly.

Only eigenvalues are wanted, so the reflectors are not accumulated and are
applied to the active diagonal block only.
**********/

#include "ngspice/ngspice.h"
#include <float.h>
#include <math.h>
#include <string.h>

#include "pssshoot.h"

#define EIG_MAX_STEPS 120    /* QR steps allowed per split */
#define EIG_PATIENCE  30     /* after so many, rounding error of the whole matrix is negligible */
#define EIG_STALL     10     /* after so many steps without a split, use other shifts once */

/* Square matrix, stored by rows. */
typedef struct {
    double *v;
    int n;
} EigMat;

#define AT(M, row, col) ((M)->v[(size_t) (row) * (size_t) (M)->n + (size_t) (col)])

/* Replace x[0..len-1] by the vector u of the reflector that maps x onto
 * beta * e1, and return beta.  *g is the factor of the reflector; it is 0
 * if x is a multiple of e1 already, when no reflection is needed.  u is not
 * normalized: that would round, also where the reflector is exact. */
static double
reflector_make(double *x, int len, double *g)
{
    double big = 0.0, rest = 0.0, norm;
    int i;

    for (i = 1; i < len; i++)
        if (fabs(x[i]) > big)
            big = fabs(x[i]);
    *g = 0.0;
    if (big == 0.0)
        return x[0];

    if (fabs(x[0]) > big)
        big = fabs(x[0]);
    for (i = 0; i < len; i++)
        x[i] /= big;
    for (i = 1; i < len; i++)
        rest += x[i] * x[i];
    norm = copysign(sqrt(x[0] * x[0] + rest), x[0]);

    x[0] += norm;            /* same sign: no cancellation */
    *g = 2.0 / (x[0] * x[0] + rest);
    return -norm * big;
}

/* M := P M for the rows at .. at+len-1, in the columns from .. to */
static void
reflect_rows(EigMat *M, const double *u, double g, int len, int at, int from, int to)
{
    int i, col;

    for (col = from; col <= to; col++) {
        double dot = 0.0;
        for (i = 0; i < len; i++)
            dot += u[i] * AT(M, at + i, col);
        dot *= g;
        for (i = 0; i < len; i++)
            AT(M, at + i, col) -= dot * u[i];
    }
}

/* M := M P for the columns at .. at+len-1, in the rows from .. to */
static void
reflect_cols(EigMat *M, const double *u, double g, int len, int at, int from, int to)
{
    int i, row;

    for (row = from; row <= to; row++) {
        double *part = &AT(M, row, at);
        double dot = 0.0;
        for (i = 0; i < len; i++)
            dot += u[i] * part[i];
        dot *= g;
        for (i = 0; i < len; i++)
            part[i] -= dot * u[i];
    }
}

/* Similarity transformation to upper Hessenberg form; u: work, n entries */
static void
to_hessenberg(EigMat *H, double *u)
{
    int col, i;

    for (col = 0; col + 2 < H->n; col++) {
        int first = col + 1, len = H->n - first;
        double beta, g;

        for (i = 0; i < len; i++)
            u[i] = AT(H, first + i, col);
        beta = reflector_make(u, len, &g);
        if (g == 0.0)
            continue;
        AT(H, first, col) = beta;
        for (i = 1; i < len; i++)
            AT(H, first + i, col) = 0.0;
        reflect_rows(H, u, g, len, first, first, H->n - 1);
        reflect_cols(H, u, g, len, first, 0, H->n - 1);
    }
}

/* Eigenvalues of the diagonal block that starts at row k.  With the half
 * difference h of its diagonal they are  mean +- sqrt(h h + b c). */
static void
solve_two_by_two(const EigMat *H, int k, PSScomplex *pair)
{
    double a = AT(H, k, k), b = AT(H, k, k + 1);
    double c = AT(H, k + 1, k), d = AT(H, k + 1, k + 1);
    double half = 0.5 * a - 0.5 * d;
    double disc = half * half + b * c;

    if (disc < 0.0) {
        pair[0].re = pair[1].re = d + half;
        pair[1].im = sqrt(-disc);
        pair[0].im = -pair[1].im;
    } else {
        /* the root away from d without cancellation, the other from the
         * product of the two offsets from d, which is -b c */
        double far = half + copysign(sqrt(disc), half);
        pair[0].re = d + far;
        pair[1].re = (far != 0.0) ? d - b * (c / far) : d;
        pair[0].im = pair[1].im = 0.0;
    }
}

/* One implicit double-shift QR step on the block top .. bot (3 rows or more) */
static void
francis_step(EigMat *H, int top, int bot, int other_shifts)
{
    double u[3], h00, h11, h01, h10, h21;
    int k, i, j;

    h00 = AT(H, top, top);
    h01 = AT(H, top, top + 1);
    h10 = AT(H, top + 1, top);
    h11 = AT(H, top + 1, top + 1);
    h21 = AT(H, top + 2, top + 1);

    /* First column of M, divided by h10 (not zero in an unsplit block).
     * For shifts from the last block [a b; c d]:
     *   h00 h00 - s h00 + t = (h00 - a) (h00 - d) - b c */
    if (other_shifts) {
        /* a double real shift off the diagonal breaks a cycle */
        double away = h00 - (AT(H, bot, bot) + 0.9 * (fabs(AT(H, bot, bot - 1)) +
                                                     fabs(AT(H, bot - 1, bot - 2))));
        u[0] = away * (away / h10) + h01;
        u[1] = away + (h11 - h00) + away;
    } else {
        double to_a = h00 - AT(H, bot - 1, bot - 1);
        double to_d = h00 - AT(H, bot, bot);
        double b = AT(H, bot - 1, bot), c = AT(H, bot, bot - 1);
        u[0] = (to_a * to_d - b * c) / h10 + h01;
        u[1] = to_a + to_d + (h11 - h00);
    }
    u[2] = h21;

    for (k = top; k < bot; k++) {
        int len = (bot - k >= 2) ? 3 : 2;
        int last = (k + 3 < bot) ? k + 3 : bot;
        double beta, g;

        if (k > top)
            for (i = 0; i < len; i++)
                u[i] = AT(H, k + i, k - 1);
        beta = reflector_make(u, len, &g);
        if (g == 0.0)
            continue;
        if (k > top) {
            AT(H, k, k - 1) = beta;
            for (j = 1; j < len; j++)
                AT(H, k + j, k - 1) = 0.0;
        }
        reflect_rows(H, u, g, len, k, k, bot);
        reflect_cols(H, u, g, len, k, top, last);
    }
}

/* Is the entry left of the diagonal in this row negligible: next to its
 * diagonal neighbours, or in absolute size?  The largest entry of the whole
 * matrix is about 1. */
static int
splits_at(const EigMat *H, int row, double tiny)
{
    double left = fabs(AT(H, row, row - 1));
    double near = fabs(AT(H, row, row)) + fabs(AT(H, row - 1, row - 1));

    return left <= DBL_EPSILON * near || left <= tiny;
}

/* Eigenvalues of an upper Hessenberg matrix, which is destroyed */
static int
hessenberg_eigenvalues(EigMat *H, PSScomplex *eig)
{
    int bot = H->n - 1, steps = 0;

    while (bot >= 0) {
        /* Small eigenvalues keep their relative accuracy where possible.
         * Next to a multiple eigenvalue at 0 the diagonal is only rounding
         * noise and the first test may never hold; an entry below the
         * rounding error of the matrix may be dropped then. */
        double tiny = (steps < EIG_PATIENCE) ? DBL_EPSILON * DBL_EPSILON : H->n * DBL_EPSILON;
        int top = bot;

        while (top > 0 && !splits_at(H, top, tiny))
            top--;

        if (bot - top < 2) {
            if (top == bot) {
                eig[bot].re = AT(H, bot, bot);
                eig[bot].im = 0.0;
            } else {
                solve_two_by_two(H, top, &eig[top]);
            }
            bot = top - 1;
            steps = 0;
        } else {
            if (steps == EIG_MAX_STEPS)
                return -1;
            steps++;
            francis_step(H, top, bot, steps % EIG_STALL == 0);
        }
    }
    return 0;
}

/* Eigenvalues of the n * n matrix Ain, stored by rows.  eig[] has room for
 * n entries; a conjugate pair is adjacent, negative imaginary part first.
 * Returns 0, or -1 if an entry is not finite or the iteration does not
 * converge: eig[] must not be used then. */
int
pss_eigenvalues(const double *Ain, int n, PSScomplex *eig)
{
    EigMat H;
    double *work, norm = 0.0;
    size_t i, count;
    int err, k, power;

    if (n <= 0)
        return -1;

    count = (size_t) n * (size_t) n;
    for (i = 0; i < count; i++) {
        if (!isfinite(Ain[i]))
            return -1;
        if (fabs(Ain[i]) > norm)
            norm = fabs(Ain[i]);
    }

    H.n = n;
    H.v = TMALLOC(double, count);
    work = TMALLOC(double, n);

    /* A power of two brings the largest entry near 1 without rounding, so
     * that no product below overflows. */
    (void) frexp(norm, &power);
    for (i = 0; i < count; i++)
        H.v[i] = ldexp(Ain[i], -power);

    to_hessenberg(&H, work);
    err = hessenberg_eigenvalues(&H, eig);
    for (k = 0; err == 0 && k < n; k++) {
        eig[k].re = ldexp(eig[k].re, power);
        eig[k].im = ldexp(eig[k].im, power);
    }

    tfree(work);
    tfree(H.v);
    return err;
}

/* Classify the Floquet multiplier set: spectral radius (max |lambda_i|)
 * plus which multiplier is dominant and why. See pssshoot.h for the
 * PSSfloquet fields. SUSPECTED CAUSE 1's specific failure mode (a slow
 * oscillation from an unresolved complex-conjugate dominant pair) is
 * exactly what pss_eigenvalues() resolves that power iteration could not:
 * report the dominant pair's angle, not just its magnitude. */
void
pss_classify_floquet(const PSScomplex *eig, int n, PSSfloquet *out)
{
    int i, dom = 0;
    double domabs;

    memset(out, 0, sizeof *out);
    if (n <= 0) {
        out->valid = 0;
        return;
    }
    out->valid = 1;
    domabs = hypot(eig[0].re, eig[0].im);
    for (i = 1; i < n; i++) {
        double a = hypot(eig[i].re, eig[i].im);
        if (a > domabs) { domabs = a; dom = i; }
    }
    out->dominant = eig[dom];
    out->spectral_radius = domabs;
    out->unstable = (domabs >= 1.0);

    /* Period-doubling: a real eigenvalue near -1 (angle ~180deg), whether
     * or not it is the single largest-magnitude one -- report it if
     * present among multipliers close to the unit circle, since a real
     * lambda<=-1 elsewhere in the spectrum but still >=1 in magnitude is
     * exactly the period-2 subharmonic signature (peak-current-mode
     * without slope compensation, refs/README.md's R4 D~0.55 case). */
    out->period_doubling = 0;
    out->oscillation = 0;
    for (i = 0; i < n; i++) {
        double a = hypot(eig[i].re, eig[i].im);
        if (a < 0.999 * domabs - 1e-12)
            continue;   /* only consider multipliers at/near the dominant magnitude */
        if (fabs(eig[i].im) < 1e-6 * (a > 1e-12 ? a : 1.0) && eig[i].re < 0.0) {
            out->period_doubling = 1;
        } else if (fabs(eig[i].im) > 1e-6 * (a > 1e-12 ? a : 1.0)) {
            out->oscillation = 1;
        }
    }
}
