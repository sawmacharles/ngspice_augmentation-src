/* tline_common.h
 * common definitions for all transmission lines
 */

/* ===========================================================================
 FILE   tline_common.h
 Copyright 2025 Vadim Kuznetsov

 Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

 1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

 2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

 3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

 THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS “AS IS” AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

 */


#ifndef TLINE_COMMON_H
#define TLINE_COMMON_H

// Constants

#ifdef _MSC_VER
#ifndef M_E
  #define M_E        2.7182818284590452354    // e
#endif
#ifndef M_PI
  #define M_PI       3.14159265358979323846   // pi
#endif
#define M_LN2      0.69314718055994530942   // log_e 2
#define M_PI_2     1.57079632679489661923   // pi/2
#define M_PI_4     0.785398163397448309616  // pi/4
#define M_1_PI     0.318309886183790671538  // 1/pi
#define M_2_PI     0.636619772367581343076  // 2/pi
#endif

#define Z0 (120*M_PI)
#define z0 50.0
#define MU0 (4*M_PI*1e-7)

#define C0 299792458.0

#define GMIN 1e-12

// Functions
#define sqr(x) ((x)*(x))
#define cubic(x) ((x)*(x)*(x))
#define quadr(x) ((x)*(x)*(x)*(x))

#define coth(x) (1.0/tanh(x))
#define sech(x) (1.0/cosh(x))
#define cosech(x) (1.0/sinh(x))

// Transient history of a line: voltages and currents at its ports, one entry
// per accepted time point plus the point being solved.
// 2-port lines store V1 V2 I1 I2, 4-port (coupled) lines V1..V4 I1..I4.

#define PORT_NUM 4
#define LINE_HIST_MAX (2 * PORT_NUM)

typedef struct line_hist {
    int width;                  // values per entry
    int first, count, size;     // entries in buf: first used, used, allocated
    double *buf;                // size * (1 + width): time, values
    double op[LINE_HIST_MAX];   // values at the operating point (time 0)
} line_hist_t;

// Values at the operating point; the line had them for all times before 0.
void line_hist_op(line_hist_t **hist, int width, const double *val);

// Enter the point being solved. t_prev is the previous time point, max_delay
// the longest delay that will be asked for.
void line_hist_put(line_hist_t **hist, int width, double time, double t_prev,
        double max_delay, const double *val);

// Values at an earlier time, linear between points. Returns the share of the
// point being solved in them (0 unless the time step is longer than the delay).
double line_hist_get(const line_hist_t *hist, double time, double *val);

// Sharp corner (an edge out of or into a flat line) in V + z*I of any port at the
// accepted point before the last one: its time, or -1 if there is none. It
// reaches the other end one delay later and needs a breakpoint there.
double line_hist_corner(const line_hist_t *hist, double z);

void line_hist_delete(line_hist_t **hist);

// Coupled lines: port voltages and their derivatives from the waves of both
// modes. Lines are 1-2 and 4-3. past_e, past_o are the port values one delay
// of that mode ago, ke, ko the attenuation, we, wo the share of the present
// values in past_e, past_o.
void coupled_line_eval(double ze, double zo, double ke, double ko,
        double we, double wo, const double *Ip,
        const double *past_e, const double *past_o,
        double *V, double dVdV[PORT_NUM][PORT_NUM],
        double dVdI[PORT_NUM][PORT_NUM]);

#endif
