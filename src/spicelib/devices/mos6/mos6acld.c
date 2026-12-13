/**********
Copyright 1990 Regents of the University of California.  All rights reserved.
Author: 1985 Thomas L. Quarles
Modified: 2000 AlansFixes
**********/
/*
 */

#include "ngspice/ngspice.h"
#include "ngspice/cktdefs.h"
#include "mos6defs.h"
#include "ngspice/sperror.h"
#include "ngspice/suffix.h"


int
MOS6acLoad(GENmodel *inModel, CKTcircuit *ckt)
{
    MOS6model *model = (MOS6model*)inModel;
    MOS6instance *here;
    int xnrm;
    int xrev;
    double xgs;
    double xgd;
    double xgb;
    double m;
    double xbd;
    double xbs;
    double capgs;
    double capgd;
    double capgb;
    double GateBulkOverlapCap;
    double GateDrainOverlapCap;
    double GateSourceOverlapCap;
    double EffectiveLength;

    for( ; model != NULL; model = MOS6nextModel(model)) {
        for(here = MOS6instances(model); here!= NULL;
                here = MOS6nextInstance(here)) {
        
            m = here->MOS6m;
            if (here->MOS6mode < 0) {
                xnrm=0;
                xrev=1;
            } else {
                xnrm=1;
                xrev=0;
            }
            /*
             *     meyer's model parameters
             */
            EffectiveLength=here->MOS6l - 2*model->MOS6latDiff;
            
            GateSourceOverlapCap = model->MOS6gateSourceOverlapCapFactor * 
                    here->MOS6w;
            GateDrainOverlapCap = model->MOS6gateDrainOverlapCapFactor * 
                    here->MOS6w;
            GateBulkOverlapCap = model->MOS6gateBulkOverlapCapFactor * 
                    EffectiveLength;
                    
            capgs = ( *(ckt->CKTstate0+here->MOS6capgs)+ 
                      *(ckt->CKTstate0+here->MOS6capgs) +
                      GateSourceOverlapCap );
            capgd = ( *(ckt->CKTstate0+here->MOS6capgd)+ 
                      *(ckt->CKTstate0+here->MOS6capgd) +
                      GateDrainOverlapCap );
            capgb = ( *(ckt->CKTstate0+here->MOS6capgb)+ 
                      *(ckt->CKTstate0+here->MOS6capgb) +
                      GateBulkOverlapCap );
            xgs = capgs * ckt->CKTomega;
            xgd = capgd * ckt->CKTomega;
            xgb = capgb * ckt->CKTomega;
            xbd  = here->MOS6capbd * ckt->CKTomega;
            xbs  = here->MOS6capbs * ckt->CKTomega;
            /*
             *    load matrix
             */

            *(here->MOS6GgPtr +1) += m * (xgd+xgs+xgb);
            *(here->MOS6BbPtr +1) += m * (xgb+xbd+xbs);
            *(here->MOS6DPdpPtr +1) += m * (xgd+xbd);
            *(here->MOS6SPspPtr +1) += m * (xgs+xbs);
            *(here->MOS6GbPtr +1) -= m * (xgb);
            *(here->MOS6GdpPtr +1) -= m * (xgd);
            *(here->MOS6GspPtr +1) -= m * (xgs);
            *(here->MOS6BgPtr +1) -= m * (xgb);
            *(here->MOS6BdpPtr +1) -= m * (xbd);
            *(here->MOS6BspPtr +1) -= m * (xbs);
            *(here->MOS6DPgPtr +1) -= m * (xgd);
            *(here->MOS6DPbPtr +1) -= m * (xbd);
            *(here->MOS6SPgPtr +1) -= m * (xgs);
            *(here->MOS6SPbPtr +1) -= m * (xbs);
            *(here->MOS6DdPtr) += m * (here->MOS6drainConductance);
            *(here->MOS6SsPtr) += m * (here->MOS6sourceConductance);
            *(here->MOS6BbPtr) += m * (here->MOS6gbd+here->MOS6gbs);
            *(here->MOS6DPdpPtr) += m * (here->MOS6drainConductance+
                    here->MOS6gds+here->MOS6gbd+
                    xrev*(here->MOS6gm+here->MOS6gmbs));
            *(here->MOS6SPspPtr) += m * (here->MOS6sourceConductance+
                    here->MOS6gds+here->MOS6gbs+
                    xnrm*(here->MOS6gm+here->MOS6gmbs));
            *(here->MOS6DdpPtr) -= m * (here->MOS6drainConductance);
            *(here->MOS6SspPtr) -= m * (here->MOS6sourceConductance);
            *(here->MOS6BdpPtr) -= m * (here->MOS6gbd);
            *(here->MOS6BspPtr) -= m * (here->MOS6gbs);
            *(here->MOS6DPdPtr) -= m * (here->MOS6drainConductance);
            *(here->MOS6DPgPtr) += m * ((xnrm-xrev)*here->MOS6gm);
            *(here->MOS6DPbPtr) += m * (-here->MOS6gbd+(xnrm-xrev)*here->MOS6gmbs);
            *(here->MOS6DPspPtr) -= m * (here->MOS6gds+
                    xnrm*(here->MOS6gm+here->MOS6gmbs));
            *(here->MOS6SPgPtr) -= m * ((xnrm-xrev)*here->MOS6gm);
            *(here->MOS6SPsPtr) -= m * (here->MOS6sourceConductance);
            *(here->MOS6SPbPtr) -= m * (here->MOS6gbs+(xnrm-xrev)*here->MOS6gmbs);
            *(here->MOS6SPdpPtr) -= m * (here->MOS6gds+
                    xrev*(here->MOS6gm+here->MOS6gmbs));

        }
    }
    return(OK);
}
