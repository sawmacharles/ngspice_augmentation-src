/* tline_common.c
 * common definitions for all transmission lines
 */

/* ===========================================================================
 FILE   tline_common.c
 Copyright 2025 Vadim Kuznetsov

 Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

 1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

 2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

 3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

 THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS “AS IS” AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "tline_common.h"

static line_hist_t *line_hist_new (line_hist_t **hist, int width)
{
    if (*hist == NULL) {
        *hist = (line_hist_t *) calloc(1, sizeof(line_hist_t));
        if (*hist == NULL) {
            fprintf(stderr, "transmission line model: out of memory\n");
            exit(1);
        }
        (*hist)->width = width;
    }
    return *hist;
}

static double *entry (const line_hist_t *h, int i)
{
    return h->buf + (size_t) (h->first + i) * (size_t) (1 + h->width);
}

static void append (line_hist_t *h, double time, const double *val)
{
    size_t len = (size_t) (1 + h->width);

    if (h->first + h->count == h->size) {
        if (h->first > h->size / 2) {
            // more than half of the buffer is outdated: move down
            memmove(h->buf, entry(h, 0), (size_t) h->count * len * sizeof(double));
            h->first = 0;
        }
        else {
            int size = h->size ? 2 * h->size : 64;
            double *buf = (double *) realloc(h->buf, (size_t) size * len * sizeof(double));
            if (buf == NULL) {
                fprintf(stderr, "transmission line model: out of memory\n");
                exit(1);
            }
            h->buf = buf;
            h->size = size;
        }
    }
    h->count++;
    double *e = entry(h, h->count - 1);
    e[0] = time;
    memcpy(e + 1, val, (size_t) h->width * sizeof(double));
}

void line_hist_op (line_hist_t **hist, int width, const double *val)
{
    line_hist_t *h = line_hist_new(hist, width);
    memcpy(h->op, val, (size_t) width * sizeof(double));
}

void line_hist_put (line_hist_t **hist, int width, double time, double t_prev,
        double max_delay, const double *val)
{
    line_hist_t *h = line_hist_new(hist, width);

    // a run starts: forget an earlier one
    if (t_prev <= 0)
        h->first = h->count = 0;

    // an earlier iteration of this point, or points that were rejected
    while (h->count > 0 && entry(h, h->count - 1)[0] >= time)
        h->count--;

    if (h->count == 0) {
        h->first = 0;
        append(h, t_prev > 0 && t_prev < time ? t_prev : 0.0, h->op);
    }
    else {
        // The last entry is accepted now: no later call asks for a time before
        // it minus the delay. Keep one entry at or before that time, and
        // three in all for line_hist_corner().
        double old = entry(h, h->count - 1)[0] - max_delay;
        while (h->count > 3 && entry(h, 1)[0] <= old) {
            h->first++;
            h->count--;
        }
    }
    append(h, time, val);
}

double line_hist_get (const line_hist_t *h, double time, double *val)
{
    int lo = 0, hi = h->count - 1, i;
    size_t bytes = (size_t) h->width * sizeof(double);

    if (time <= entry(h, lo)[0]) {
        memcpy(val, entry(h, lo) + 1, bytes);
        return hi == lo ? 1.0 : 0.0;
    }
    if (time >= entry(h, hi)[0]) {
        memcpy(val, entry(h, hi) + 1, bytes);
        return 1.0;
    }
    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if (entry(h, mid)[0] <= time)
            lo = mid;
        else
            hi = mid;
    }
    const double *a = entry(h, lo), *b = entry(h, hi);
    double w = (time - a[0]) / (b[0] - a[0]);
    for (i = 1; i <= h->width; i++)
        val[i - 1] = a[i] + w * (b[i] - a[i]);
    return hi == h->count - 1 ? w : 0.0;
}

double line_hist_corner (const line_hist_t *h, double z)
{
    int n = h->count - 2;       // the last accepted point
    int ports = h->width / 2, i;

    // before time 0 the line is at rest
    if (n < 1 || (n == 1 && entry(h, 0)[0] > 0))
        return -1.0;
    const double *c = entry(h, n), *b = entry(h, n - 1);
    const double *a = n > 1 ? entry(h, n - 2) : b;

    for (i = 1; i <= ports; i++) {
        double va = a[i] + z * a[i + ports];
        double vb = b[i] + z * b[i + ports];
        double vc = c[i] + z * c[i + ports];
        double d1 = (vc - vb) / (c[0] - b[0]);
        double d2 = n > 1 ? (vb - va) / (b[0] - a[0]) : 0.0;
        double level = fmax(fabs(va), fmax(fabs(vb), fabs(vc)));

        // Changes far below the usual tolerance do not count, or the echoes
        // on a mismatched line would set breakpoints for ever.
        if (fmin(fabs(d1), fabs(d2)) <= 1e-3 * fmax(fabs(d1), fabs(d2)) &&
                fmax(fabs(vc - vb), fabs(vb - va)) > 1e-4 * level + 1e-7)
            return b[0];
    }
    return -1.0;
}

void line_hist_delete (line_hist_t **hist)
{
    if (*hist == NULL)
        return;
    free((*hist)->buf);
    free(*hist);
    *hist = NULL;
}

void coupled_line_eval (double ze, double zo, double ke, double ko,
        double we, double wo, const double *Ip,
        const double *past_e, const double *past_o,
        double *V, double dVdV[PORT_NUM][PORT_NUM],
        double dVdI[PORT_NUM][PORT_NUM])
{
    static const int same[PORT_NUM] = { 3, 2, 1, 0 };   // other line, same end
    static const int far[PORT_NUM]  = { 1, 0, 3, 2 };   // same line, other end
    int i;

    for (i = 0; i < PORT_NUM; i++) {
        int s = same[i], f = far[i], d = same[far[i]];
        const double *Ve = past_e, *Ie = past_e + PORT_NUM;
        const double *Vo = past_o, *Io = past_o + PORT_NUM;

        V[i] = 0.5 * (ze * (Ip[i] + Ip[s]) + zo * (Ip[i] - Ip[s])
             + ke * (Ve[f] + Ve[d] + ze * (Ie[f] + Ie[d]))
             + ko * (Vo[f] - Vo[d] + zo * (Io[f] - Io[d])));

        dVdV[i][i] = dVdV[i][s] = 0.0;
        dVdV[i][f] = 0.5 * (ke * we + ko * wo);
        dVdV[i][d] = 0.5 * (ke * we - ko * wo);
        dVdI[i][i] = 0.5 * (ze + zo);
        dVdI[i][s] = 0.5 * (ze - zo);
        dVdI[i][f] = 0.5 * (ze * ke * we + zo * ko * wo);
        dVdI[i][d] = 0.5 * (ze * ke * we - zo * ko * wo);
    }
}
