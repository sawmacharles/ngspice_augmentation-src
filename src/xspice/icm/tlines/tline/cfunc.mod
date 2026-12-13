/* ===========================================================================
	FILE    cfunc.mod for cm_tline
	Copyright 2025 Vadim Kuznetsov

	Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

	1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

	2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

	3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

	THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS “AS IS” AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

 */

#include <stdio.h>
#include <string.h>
#include <math.h>
#include <complex.h>

#include "msline_common.h"
#include "tline_common.h"

#ifdef _MSC_VER
typedef _Dcomplex DoubleComplex;  // double complex
#else
typedef double complex DoubleComplex;
#endif

#ifdef _MSC_VER
static DoubleComplex divide(DoubleComplex n1, DoubleComplex n2)
    {
        DoubleComplex rez;
        double denom = n2._Val[0] * n2._Val[0] + n2._Val[1] * n2._Val[1];
        rez._Val[0] = (n1._Val[0] * n2._Val[0] + n1._Val[1] * n2._Val[1]) / denom;
        rez._Val[1] = (n1._Val[1] * n2._Val[0] - n1._Val[0] * n2._Val[1]) / denom;
        return rez;
    }

static DoubleComplex rdivide(double n1, DoubleComplex n2)
    {
        DoubleComplex rez;
        double denom = n2._Val[0] * n2._Val[0] + n2._Val[1] * n2._Val[1];
        rez._Val[0] = (n1 * n2._Val[0]) / denom;
        rez._Val[1] = (-1. * n1 * n2._Val[1]) / denom;
        return rez;
    }
#endif


static void cm_tline_callback(ARGS, Mif_Callback_Reason_t reason);

void cm_tline (ARGS)
{
	Complex_t   z11, z21;


	/* how to get properties of this component, e.g. L, W */
	double z = PARAM(z);
	double l = PARAM(l);
	double a = PARAM(a);

	double alpha = a*log(10.0)/20.0;  // dB to neper, per length

	/* Initialize/access instance specific storage for capacitor voltage */
	if(INIT) {
        CALLBACK = cm_tline_callback;
        STATIC_VAR(sim_points_data) = NULL;
	}

	/* Compute the output */
	if(ANALYSIS == AC) {
		double beta = RAD_FREQ/C0;
#ifdef _MSC_VER
		DoubleComplex g = _Cbuild(alpha, beta);
		DoubleComplex _Z11 = rdivide(z, ctanh(_Cmulcr(g, l)));
		DoubleComplex _Z21 = rdivide(z, csinh(_Cmulcr(g, l)));
#else
		DoubleComplex g = alpha + beta*I;
		DoubleComplex _Z11 = z / ctanh(g*l);
		DoubleComplex _Z21 = z / csinh (g*l);
#endif

		z11.real = creal(_Z11);
		z11.imag = cimag(_Z11);
		z21.real = creal(_Z21);
		z21.imag = cimag(_Z21);


		AC_GAIN(in, in) = z11; AC_GAIN(out,out) = z11;
		AC_GAIN(in,out) = z21; AC_GAIN(out,in) = z21;
	}
	else {  // DC and transient
		double k = exp(-alpha*l);  // attenuation of the line
		double now[4], past[4], w = 1.0;
		line_hist_t **hist = (line_hist_t **) &(STATIC_VAR(sim_points_data));

		now[0] = INPUT(V1sens);
		now[1] = INPUT(V2sens);
		now[2] = INPUT(in);
		now[3] = INPUT(out);

		if (ANALYSIS == TRANSIENT) {
			double delay = l/C0;
			line_hist_put(hist, 4, TIME, T(1), delay, now);
			w = line_hist_get(*hist, TIME - delay, past);

			double corner = line_hist_corner(*hist, z);
			if (corner >= 0 && corner + delay > T(1))
				cm_analog_set_perm_bkpt(corner + delay);
		}
		else {
			memcpy(past, now, sizeof(now));
			if (ANALYSIS == DC)
				line_hist_op(hist, 4, now);
		}

		OUTPUT(in) = z*now[2] + k*(past[1] + z*past[3]);
		OUTPUT(out) = z*now[3] + k*(past[0] + z*past[2]);

		PARTIAL(in,in) = z;
		PARTIAL(in,out) = k*w*z;
		PARTIAL(in,V1sens) = 0.0;
		PARTIAL(in,V2sens) = k*w;
		PARTIAL(out,out) = z;
		PARTIAL(out,in) = k*w*z;
		PARTIAL(out,V2sens) = 0.0;
		PARTIAL(out,V1sens) = k*w;
	}
}

static void cm_tline_callback(ARGS, Mif_Callback_Reason_t reason)
{
    switch (reason) {
        case MIF_CB_DESTROY:
            line_hist_delete((line_hist_t **)&(STATIC_VAR(sim_points_data)));
            break;
        default: break;
    }
}
