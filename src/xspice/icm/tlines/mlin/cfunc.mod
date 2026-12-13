/* ===========================================================================
	FILE    cfunc.mod for cm_mlin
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

#include "tline_common.h"

#include "msline_common.h"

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




static double zl, alpha, beta, ereff;

static void cm_mline_callback(ARGS, Mif_Callback_Reason_t reason);

static void calcPropagation (double W, int SModel, int DModel,
                             double er, double h, double t, double tand, double rho, double D,
                             double frequency) {

	/* local variables */
	double ac, ad;
	double ZlEff, ErEff, WEff, ZlEffFreq, ErEffFreq;

	// quasi-static effective dielectric constant of substrate + line and
	// the impedance of the microstrip line
	mslineAnalyseQuasiStatic (W, h, t, er, SModel, &ZlEff, &ErEff, &WEff);

	// analyse dispersion of Zl and Er (use WEff here?)
	mslineAnalyseDispersion (W, h, er, ZlEff, ErEff, frequency, DModel,
			&ZlEffFreq, &ErEffFreq);

	// analyse losses of line
	analyseLoss (W, t, er, rho, D, tand, ZlEff, ZlEff, ErEff,
			frequency, HAMMERSTAD, &ac, &ad);

	// calculate propagation constants and reference impedance
	zl    = ZlEffFreq;
	ereff = ErEffFreq;
	alpha = ac + ad;
	beta  = sqrt (ErEffFreq) * 2 * M_PI * frequency / C0;
}

void cm_mlin (ARGS)
{
	Complex_t   z11, z21;


	/* how to get properties of this component, e.g. L, W */
	double W = PARAM(w);
	double l = PARAM(l);
	int SModel = PARAM(model);
	int DModel = PARAM(disp);
    int TModel = PARAM(tranmodel);

	/* how to get properties of the substrate, e.g. Er, H */
	double er    = PARAM(er);
	double h     = PARAM(h);
	double t     = PARAM(t);
	double tand  = PARAM(tand);
	double rho   = PARAM(rho);
	double D     = PARAM(d);



	/* Initialize/access instance specific storage for capacitor voltage */
	if(INIT) {
        CALLBACK = cm_mline_callback;
        STATIC_VAR(sim_points_data) = NULL;
	}

	/* Compute the output */
	if(ANALYSIS == AC) {
	    double frequency = RAD_FREQ/(2.0*M_PI);
		calcPropagation(W,SModel,DModel,er,h,t,tand,rho,D,frequency);
#ifdef _MSC_VER
		DoubleComplex g = _Cbuild(alpha, beta);
		DoubleComplex _Z11 = rdivide(zl, ctanh(_Cmulcr(g, l)));
		DoubleComplex _Z21 = rdivide(zl, csinh(_Cmulcr(g, l)));
		z11.real = creal(_Z11); z11.imag = cimag(_Z11);
		z21.real = creal(_Z21); z21.imag = cimag(_Z21);
#else
		DoubleComplex g = alpha + beta*I;
		DoubleComplex _Z11 = zl / ctanh(g*l);
		DoubleComplex _Z21 = zl / csinh(g*l);
		z11.real = creal(_Z11); z11.imag = cimag(_Z11);
		z21.real = creal(_Z21); z21.imag = cimag(_Z21);
#endif

		z11.real = creal(_Z11); z11.imag = cimag(_Z11);
		z21.real = creal(_Z21); z21.imag = cimag(_Z21);

		AC_GAIN(port1,port1) = z11; AC_GAIN(port2,port2) = z11;
		AC_GAIN(port1,port2) = z21; AC_GAIN(port2,port1) = z21;
	}
	else {  // DC and transient
		// losses are not modelled here (zero at frequency 0)
		calcPropagation(W,SModel,DModel,er,h,t,tand,rho,D,0);
		double now[4], past[4], w = 1.0;
		line_hist_t **hist = (line_hist_t **) &(STATIC_VAR(sim_points_data));

		now[0] = INPUT(V1sens);
		now[1] = INPUT(V2sens);
		now[2] = INPUT(port1);
		now[3] = INPUT(port2);

		if (ANALYSIS == TRANSIENT && TModel == TRAN_FULL) {
			double delay = l/C0 * sqrt(ereff);
			line_hist_put(hist, 4, TIME, T(1), delay, now);
			w = line_hist_get(*hist, TIME - delay, past);

			double corner = line_hist_corner(*hist, zl);
			if (corner >= 0 && corner + delay > T(1))
				cm_analog_set_perm_bkpt(corner + delay);
		}
		else {
			memcpy(past, now, sizeof(now));
			if (ANALYSIS == DC)
				line_hist_op(hist, 4, now);
		}

		OUTPUT(port1) = zl*now[2] + 1.0*(past[1] + zl*past[3]);
		OUTPUT(port2) = zl*now[3] + 1.0*(past[0] + zl*past[2]);

		PARTIAL(port1,port1) = zl;
		PARTIAL(port1,port2) = 1.0*w*zl;
		PARTIAL(port1,V1sens) = 0.0;
		PARTIAL(port1,V2sens) = 1.0*w;
		PARTIAL(port2,port2) = zl;
		PARTIAL(port2,port1) = 1.0*w*zl;
		PARTIAL(port2,V2sens) = 0.0;
		PARTIAL(port2,V1sens) = 1.0*w;
	}
}

static void cm_mline_callback(ARGS, Mif_Callback_Reason_t reason)
{
    switch (reason) {
        case MIF_CB_DESTROY:
            line_hist_delete((line_hist_t **)&(STATIC_VAR(sim_points_data)));
            break;
        default: break;
    }
}

