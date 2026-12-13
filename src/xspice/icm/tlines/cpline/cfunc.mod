/* ===========================================================================
	FILE    cfunc.mod for cm_cpline
	Copyright 2025 Vadim Kuznetsov

	Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:

	1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.

	2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

	3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.

	THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS “AS IS” AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

 */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

#include "msline_common.h"
#include "tline_common.h"

#ifdef _MSC_VER
typedef _Dcomplex DoubleComplex;  // double complex
#else
typedef double complex DoubleComplex;
#endif

static void copy_complex(DoubleComplex s, Complex_t *d)
{
    d->real = creal(s);
	d->imag = cimag(s);
}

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



static void cm_cpline_callback(ARGS, Mif_Callback_Reason_t reason);

void cm_cpline (ARGS)
{
	Complex_t   z11, z12, z13, z14;

	/* how to get properties of this component, e.g. L, W */
	double l   = PARAM(l);
	double ze  = PARAM(ze);
	double zo  = PARAM(zo);
	double ere = PARAM(ere);
	double ero = PARAM(ero);
	double ae  = PARAM(ae);
	double ao  = PARAM(ao);
	ae = ae*log(10.0)/20.0;  // dB to neper, per length
	ao = ao*log(10.0)/20.0;

	if(INIT) {
        CALLBACK = cm_cpline_callback;
        STATIC_VAR(sim_points_data) = NULL;
	}

	/* Compute the output */
	if(ANALYSIS == AC) {
		double o = RAD_FREQ;

		DoubleComplex _Z11, _Z12, _Z13, _Z14;

#ifdef _MSC_VER
		double aen = ae*l;
		double ben = o*l/C0*sqrt(ere);
		double aon = ao*l;
		double bon = o*l/C0*sqrt(ero);
		DoubleComplex ge = _Cbuild(aen, ben);
		DoubleComplex go = _Cbuild(aon, bon);
        DoubleComplex tango = _Cmulcr(ctanh(go), 2.);
        DoubleComplex tange = _Cmulcr(ctanh(ge), 2.);
        DoubleComplex singo = _Cmulcr(csinh(go), 2.);
        DoubleComplex singe = _Cmulcr(csinh(ge), 2.);

        DoubleComplex zotango = rdivide(zo, tango);
        DoubleComplex zetange = rdivide(ze, tange);
        DoubleComplex zosingo = rdivide(zo, singo);
        DoubleComplex zesinge = rdivide(ze, singe);

		_Z11._Val[0] = zotango._Val[0] + zetange._Val[0];
        _Z11._Val[1] = zotango._Val[1] + zetange._Val[1];
        _Z12._Val[0] = zosingo._Val[0] + zesinge._Val[0];
        _Z12._Val[1] = zosingo._Val[1] + zesinge._Val[1];
		_Z13._Val[0] = zesinge._Val[0] - zosingo._Val[0];
		_Z13._Val[1] = zesinge._Val[1] - zosingo._Val[1];
		_Z14._Val[0] = zetange._Val[0] - zotango._Val[0];
		_Z14._Val[1] = zetange._Val[1] - zotango._Val[1];
#else
		DoubleComplex arg_e =  ae*l + I*o*l/C0*sqrt(ere);
		DoubleComplex arg_o =  ao*l + I*o*l/C0*sqrt(ero);

		_Z11 = zo / (2*ctanh(arg_o)) + ze / (2*ctanh(arg_e));
		_Z12 = zo / (2*csinh(arg_o)) + ze / (2*csinh(arg_e));
		_Z13 = ze / (2*csinh(arg_e)) - zo / (2*csinh(arg_o));
		_Z14 = ze / (2*ctanh(arg_e)) - zo / (2*ctanh(arg_o));
#endif

		copy_complex(_Z11,&z11);
		copy_complex(_Z12,&z12);
		copy_complex(_Z13,&z13);
		copy_complex(_Z14,&z14);

        AC_GAIN(p1,p1) = z11; AC_GAIN(p2,p2) = z11;
        AC_GAIN(p3,p3) = z11; AC_GAIN(p4,p4) = z11;

		AC_GAIN(p1,p2) = z12; AC_GAIN(p2,p1) = z12;
        AC_GAIN(p3,p4) = z12; AC_GAIN(p4,p3) = z12;

		AC_GAIN(p1,p3) = z13; AC_GAIN(p3,p1) = z13;
        AC_GAIN(p2,p4) = z13; AC_GAIN(p4,p2) = z13;

		AC_GAIN(p1,p4) = z14; AC_GAIN(p4,p1) = z14;
        AC_GAIN(p2,p3) = z14; AC_GAIN(p3,p2) = z14;
	}
	else {  // DC and transient
		double now[2*PORT_NUM], past_e[2*PORT_NUM], past_o[2*PORT_NUM];
		double Vout[PORT_NUM], dVdV[PORT_NUM][PORT_NUM], dVdI[PORT_NUM][PORT_NUM];
		double we = 1.0, wo = 1.0;
		line_hist_t **hist = (line_hist_t **) &(STATIC_VAR(sim_points_data));

		now[0] = INPUT(p1s);
		now[1] = INPUT(p2s);
		now[2] = INPUT(p3s);
		now[3] = INPUT(p4s);
		now[4] = INPUT(p1);
		now[5] = INPUT(p2);
		now[6] = INPUT(p3);
		now[7] = INPUT(p4);

		if (ANALYSIS == TRANSIENT) {
			// each mode has its own speed
			double delay_e = l/C0 * sqrt(ere);
			double delay_o = l/C0 * sqrt(ero);
			line_hist_put(hist, 2*PORT_NUM, TIME, T(1),
					delay_e > delay_o ? delay_e : delay_o, now);
			we = line_hist_get(*hist, TIME - delay_e, past_e);
			wo = line_hist_get(*hist, TIME - delay_o, past_o);

			double corner = line_hist_corner(*hist, zo);
			if (corner >= 0 && corner + delay_e > T(1))
				cm_analog_set_perm_bkpt(corner + delay_e);
			if (corner >= 0 && corner + delay_o > T(1))
				cm_analog_set_perm_bkpt(corner + delay_o);
		}
		else {
			memcpy(past_e, now, sizeof(now));
			memcpy(past_o, now, sizeof(now));
			if (ANALYSIS == DC)
				line_hist_op(hist, 2*PORT_NUM, now);
		}

		coupled_line_eval(ze, zo, exp(-ae*l), exp(-ao*l), we, wo, now + PORT_NUM,
				past_e, past_o, Vout, dVdV, dVdI);

		OUTPUT(p1) = Vout[0];
		OUTPUT(p2) = Vout[1];
		OUTPUT(p3) = Vout[2];
		OUTPUT(p4) = Vout[3];
		PARTIAL(p1,p1s) = dVdV[0][0]; PARTIAL(p1,p1) = dVdI[0][0];
		PARTIAL(p1,p2s) = dVdV[0][1]; PARTIAL(p1,p2) = dVdI[0][1];
		PARTIAL(p1,p3s) = dVdV[0][2]; PARTIAL(p1,p3) = dVdI[0][2];
		PARTIAL(p1,p4s) = dVdV[0][3]; PARTIAL(p1,p4) = dVdI[0][3];
		PARTIAL(p2,p1s) = dVdV[1][0]; PARTIAL(p2,p1) = dVdI[1][0];
		PARTIAL(p2,p2s) = dVdV[1][1]; PARTIAL(p2,p2) = dVdI[1][1];
		PARTIAL(p2,p3s) = dVdV[1][2]; PARTIAL(p2,p3) = dVdI[1][2];
		PARTIAL(p2,p4s) = dVdV[1][3]; PARTIAL(p2,p4) = dVdI[1][3];
		PARTIAL(p3,p1s) = dVdV[2][0]; PARTIAL(p3,p1) = dVdI[2][0];
		PARTIAL(p3,p2s) = dVdV[2][1]; PARTIAL(p3,p2) = dVdI[2][1];
		PARTIAL(p3,p3s) = dVdV[2][2]; PARTIAL(p3,p3) = dVdI[2][2];
		PARTIAL(p3,p4s) = dVdV[2][3]; PARTIAL(p3,p4) = dVdI[2][3];
		PARTIAL(p4,p1s) = dVdV[3][0]; PARTIAL(p4,p1) = dVdI[3][0];
		PARTIAL(p4,p2s) = dVdV[3][1]; PARTIAL(p4,p2) = dVdI[3][1];
		PARTIAL(p4,p3s) = dVdV[3][2]; PARTIAL(p4,p3) = dVdI[3][2];
		PARTIAL(p4,p4s) = dVdV[3][3]; PARTIAL(p4,p4) = dVdI[3][3];
	}
}

static void cm_cpline_callback(ARGS, Mif_Callback_Reason_t reason)
{
    switch (reason) {
        case MIF_CB_DESTROY:
            line_hist_delete((line_hist_t **)&(STATIC_VAR(sim_points_data)));
            break;
        default: break;
    }
}
