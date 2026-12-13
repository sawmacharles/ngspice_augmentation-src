/**********
Imported from MacSpice3f4 - Antony Wilson
Modified: Paolo Nenzi
**********/

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "hfetdefs.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"


int
HFETAacLoad(GENmodel *inModel, CKTcircuit *ckt)
{
    HFETAmodel *model = (HFETAmodel*)inModel;
    HFETAinstance *here;
    double gm;
    double gds;
    double xds;
    double ggs;
    double xgs;
    double ggd;
    double xgd;
    double ggspp;
    double ggdpp;
    double gmg;
    double gmd;
    double gsd;
    double f;

    double m;

    for( ; model != NULL; model = HFETAnextModel(model)) 
    {
        for( here = HFETAinstances(model); here != NULL; 
             here = HFETAnextInstance(here)) {

            gm  = *(ckt->CKTstate0 + here->HFETAgm);
            gds = *(ckt->CKTstate0 + here->HFETAgds);
            xds = CDS*ckt->CKTomega;
            ggs = *(ckt->CKTstate0 + here->HFETAggs);
            xgs = *(ckt->CKTstate0 + here->HFETAqgs) * ckt->CKTomega;
            ggd = *(ckt->CKTstate0 + here->HFETAggd);
            xgd = *(ckt->CKTstate0 + here->HFETAqgd) * ckt->CKTomega;
            ggspp = *(ckt->CKTstate0 + here->HFETAggspp);
            ggdpp = *(ckt->CKTstate0 + here->HFETAggdpp);
            gmg = *(ckt->CKTstate0 + here->HFETAgmg);
            gmd = *(ckt->CKTstate0 + here->HFETAgmd);
            gsd = *(ckt->CKTstate0 + here->HFETAgsd);
            if(model->HFETAkappaGiven && here->HFETAdelf != 0.0) {
              f     = ckt->CKTomega/2/M_PI;
              f     = 1+0.5*model->HFETAkappa*(1+tanh((f-here->HFETAfgds)/here->HFETAdelf));
              if(*(ckt->CKTstate0 + here->HFETAvgs) < *(ckt->CKTstate0 + here->HFETAvgd))
                gds = (gds+gm)*f-gm;   /* reverse: gds+gm is the output conductance */
              else
                gds = gds*f;
            }  

            m = here->HFETAm;

            *(here->HFETAdrainDrainPtr)                 += m * (model->HFETAdrainConduct);
            *(here->HFETAsourceSourcePtr)               += m * (model->HFETAsourceConduct);
            *(here->HFETAgatePrimeGatePrimePtr)         += m * (ggd+ggs+ggspp+ggdpp+gmg+model->HFETAgateConduct);
            *(here->HFETAdrainPrimeDrainPrimePtr)       += m * (gds+ggd-gmd+model->HFETAdrainConduct+model->HFETAgf);
            *(here->HFETAsourcePrimeSourcePrimePtr)     += m * (gds+gm+ggs+gsd+model->HFETAsourceConduct+model->HFETAgi);
            *(here->HFETAsourcePrmPrmSourcePrmPrmPtr)   += m * (model->HFETAgi+ggspp);
            *(here->HFETAdrainPrmPrmDrainPrmPrmPtr)     += m * (model->HFETAgf+ggdpp);
            *(here->HFETAdrainDrainPrimePtr)            -= m * (model->HFETAdrainConduct);
            *(here->HFETAdrainPrimeDrainPtr)            -= m * (model->HFETAdrainConduct);
            *(here->HFETAsourceSourcePrimePtr)          -= m * (model->HFETAsourceConduct);
            *(here->HFETAsourcePrimeSourcePtr)          -= m * (model->HFETAsourceConduct);
            *(here->HFETAgatePrimeDrainPrimePtr)        += m * (-ggd+gmd+gsd);
            *(here->HFETAdrainPrimeGatePrimePtr)        += m * (gm-ggd-gmg);
            *(here->HFETAgatePrimeSourcePrimePtr)       -= m * (ggs+gmg+gmd+gsd);
            *(here->HFETAsourcePrimeGatePrimePtr)       += m * (-ggs-gm);
            *(here->HFETAdrainPrimeSourcePrimePtr)      += m * (-gds-gm+gmg+gmd);
            *(here->HFETAsourcePrimeDrainPrimePtr)      -= m * (gds+gsd);
            *(here->HFETAsourcePrimeSourcePrmPrmPtr)    -= m * (model->HFETAgi);            
            *(here->HFETAsourcePrmPrmSourcePrimePtr)    -= m * (model->HFETAgi);
            *(here->HFETAgatePrimeSourcePrmPrmPtr)      -= m * (ggspp);
            *(here->HFETAsourcePrmPrmGatePrimePtr)      -= m * (ggspp);
            *(here->HFETAdrainPrimeDrainPrmPrmPtr)      -= m * (model->HFETAgf);
            *(here->HFETAdrainPrmPrmDrainPrimePtr)      -= m * (model->HFETAgf);
            *(here->HFETAgatePrimeDrainPrmPrmPtr)       -= m * (ggdpp);
            *(here->HFETAdrainPrmPrmGatePrimePtr)       -= m * (ggdpp);
            *(here->HFETAgateGatePtr)                   += m * (model->HFETAgateConduct);
            *(here->HFETAgateGatePrimePtr)              -= m * (model->HFETAgateConduct);
            *(here->HFETAgatePrimeGatePtr)              -= m * (model->HFETAgateConduct);
            *(here->HFETAgatePrimeGatePrimePtr+1)       += m * (xgd+xgs);                                       
            *(here->HFETAdrainPrmPrmDrainPrmPrmPtr+1)   += m * (xgd);
            *(here->HFETAsourcePrmPrmSourcePrmPrmPtr+1) += m * (xgs);
            *(here->HFETAgatePrimeDrainPrmPrmPtr+1)     -= m * (xgd);
            *(here->HFETAgatePrimeSourcePrmPrmPtr+1)    -= m * (xgs);
            *(here->HFETAdrainPrmPrmGatePrimePtr+1)     -= m * (xgd);
            *(here->HFETAsourcePrmPrmGatePrimePtr+1)    -= m * (xgs);
            *(here->HFETAdrainPrimeDrainPrimePtr+1)     += m * (xds);
            *(here->HFETAsourcePrimeSourcePrimePtr+1)   += m * (xds);
            *(here->HFETAdrainPrimeSourcePrimePtr+1)    -= m * (xds);
            *(here->HFETAsourcePrimeDrainPrimePtr+1)    -= m * (xds);
        }
    }
    return(OK);
}
