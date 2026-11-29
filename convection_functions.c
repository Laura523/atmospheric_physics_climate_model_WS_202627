#include "convection_functions.h"
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>


// swap function
void swapdouble(double *a, double *b) {
  double temp = *a;
  *a = *b;
  *b = temp;
}

// bubble sort
void bubblesort(int length, double *variable) {
  for (int j = 0; j < length - 1; j++) {
    bool swapped = false;
    for (int i = 0; i < length - j - 1; i++) {
      if (variable[i] < variable[i + 1]) {
        swapdouble(&variable[i], &variable[i + 1]);
        swapped = true;
      }
    }
    if (!swapped)
      break;
  }
}

// convert T to potential temperature
double TtoTheta(double p, double T) {
  double p0 = 1000.0;
  double theta = T * pow(p0 / p, KAPPA);
  return theta;
}

// convert potential temperature to T
double ThetatoT(double p, double theta) {
  double p0 = 1000.0;
  double T = theta / pow(p0 / p, KAPPA);
  return T;
}

// hydrostatic height
void calcHeight(int nlyr, double dp, double *plyr, double *Tlyr,
                double *zlyr) {
  double zlev = 0.0;
  for (int i = nlyr - 1; i >= 0; i--) {
    double dz = R * Tlyr[i] * dp / (plyr[i] * G);
    zlyr[i] = zlev + dz / 2.0;
    zlev += dz;
  }
}

/*
//schwazrschild equation for energy flux  is actually steffan boltzmann  
void schwarzschild(int nlyr, double *Tlyr, double alpha,
                   double *Eup, double *Edn) {
    // Downward thermal flux: atmosphere top to bottom
    Edn[0] = 0.0;

    for (int i = 0; i < nlyr - 1; i++) {
        Edn[i + 1] =
            (1.0 - alpha) * Edn[i]
            + alpha * SIGMA * pow(Tlyr[i], 4);
    }

    // Upward flux: surface to atmosphere top
    Eup[nlyr - 1] =
        SIGMA * pow(Tlyr[nlyr - 1], 4);

    for (int i = nlyr - 2; i >= 0; i--) {
        Eup[i] =
            (1.0 - alpha) * Eup[i + 1]
            + alpha * SIGMA * pow(Tlyr[i], 4);
    }
  }

  */


//not good schwarzschild
//void schwarzschild(int nlyr, double *Tlyr, const double *tau, double lambda, double dlambda, double *Eup, double *Edn)  {
    //double emission[nlyr];
    //double alpha[nlyr];
    // Calculate spectral emission and absorption
    //for (int i = 0; i < nlyr; i++) {
      //  double exponent = h * c / (lambda * kB * Tlyr[i]);
      //  double B = (2.0 * h * c * c) /
            //       (pow(lambda, 5) * (exp(exponent) - 1.0));
        //emission[i] = M_PI * B * dlambda;
      //  alpha[i] = 1.0 - exp(-tau[i]);
    //}
    // Downward flux
    //Edn[0] = 0.0;
   // for (int i = 0; i < nlyr - 1; i++) {
   //     Edn[i + 1] = (1.0 - alpha[i]) * Edn[i]         + alpha[i] * emission[i];
    //}

    // Upward flux
//    Eup[nlyr - 1] = emission[nlyr - 1];
//    for (int i = nlyr - 2; i >= 0; i--) {

      //  Eup[i] = (1.0 - alpha[i]) * Eup[i + 1]
    //             + alpha[i] * emission[i];
  //  }
//}





//REAL Schwarzschild 
void schwarzschild(double *tau, double *B, int nlyr, double Bg, double *E_dn, double *E_up) {
    
    // Temporary radiance arrays for this specific band
    double L_dn[nlyr + 1][MU];
    double L_up[nlyr + 1][MU];

    // Local angle array setup
    double dmu = 1.0 / (double)MU;
    double mu[MU];
    for (int j = 0; j < MU; j++) {
        mu[j] = (j + 0.5) * dmu;
    }

    // 1. Downward radiance through layers
    for (int j = 0; j < MU; j++) {
        L_dn[0][j] = 0.0; // TOA boundary
        for (int i = 0; i < nlyr; i++) {
            double trans = exp(-tau[i] / mu[j]);
            L_dn[i+1][j] = L_dn[i][j] * trans + B[i] * (1.0 - trans);
        }
    }

    // 2. Downward flux (E_dn)
    for (int i = 0; i <= nlyr; i++) {
        double flux_sum = 0.0;
        for (int j = 0; j < MU; j++) {
            flux_sum += L_dn[i][j] * mu[j] * dmu;
        }
        E_dn[i] = 2.0 * M_PI * flux_sum;
    }

    // 3. Upward radiance through layers (using Bg as lower boundary)
    for (int j = 0; j < MU; j++) {
        L_up[nlyr][j] = Bg; // Surface boundary condition
        for (int i = nlyr - 1; i >= 0; i--) {
            double trans = exp(-tau[i] / mu[j]);
            L_up[i][j] = L_up[i+1][j] * trans + B[i] * (1.0 - trans);
        }
    }

    // 4. Upward flux (E_up)
    for (int i = nlyr; i >= 0; i--) {
        double flux_sum = 0.0;
        for (int j = 0; j < MU; j++) {
            flux_sum += L_up[i][j] * mu[j] * dmu;
        }
        E_up[i] = 2.0 * M_PI * flux_sum;
    }
} //*


// * grey thermal radiation model (layer 0 = top, layer nlyr-1 = surface layer)
// * mode 0: only absorbed solar radiation heats the lowest layer
// * mode 1: additionally the surface cools by sigma*T_sur^4
// * mode 2: additionally every layer absorbs/emits thermal radiation
// * (alpha per layer) and the surface receives the downward thermal radiation
// * Eup[i], Edn[i]: upward/downward flux at the top of layer i [W/m^2]
// * dQ[i]: net energy gain per area of layer i [W/m^2]
void calcRadiation(int nlyr, int mode, double alpha, double Eabs,
                   double *Tlyr, double *Eup, double *Edn, double *dQ) {
  for (int i = 0; i < nlyr; i++) { // *
    Eup[i] = 0.0;                  // *
    Edn[i] = 0.0;                  // *
    dQ[i] = 0.0;                   // *
  }                                // *

  double Esur = SIGMA * pow(Tlyr[nlyr - 1], 4); // * surface emission

  if (mode == 0) {         // *
    dQ[nlyr - 1] = Eabs;   // *
    return;                // *
  }                        // *
  if (mode == 1) {                 // *
    Eup[nlyr - 1] = Esur;          // *
    dQ[nlyr - 1] = Eabs - Esur;    // *
    return;                        // *
  }                                // *

  // * downward flux: from the top of the atmosphere (no incoming thermal
  // * radiation) down to the surface
  //Edn[0] = 0.0; // *
  //for (int i = 0; i < nlyr - 1; i++)                                  // *
   // Edn[i + 1] = Edn[i] * (1.0 - alpha) +
     //            alpha * SIGMA * pow(Tlyr[i], 4);                     // *

  // * upward flux: from the surface up to the top of the atmosphere
  //Eup[nlyr - 1] = Esur; // *
  //for (int i = nlyr - 2; i >= 0; i--)                                 // *
 //   Eup[i] = Eup[i + 1] * (1.0 - alpha) +
     //        alpha * SIGMA * pow(Tlyr[i], 4);                         // *

  // calculate upward and downward fluxes
  //void schwarzschild(int nlyr, double *Tlyr, double *Eup, double *Edn, double *alpha);


  // * atmospheric layers: absorb from above and below, emit up and down
 // for (int i = 0; i < nlyr - 1; i++)                                  // *
   // dQ[i] = alpha * (Eup[i + 1] + Edn[i]) -
   //         2.0 * alpha * SIGMA * pow(Tlyr[i], 4);                    // *

  // * surface: solar - thermal emission + downward thermal radiation
 // dQ[nlyr - 1] = Eabs - Eup[nlyr - 1] + Edn[nlyr - 1];
 
}
//woche 4 plan: stufenfunktion für optical thickness ~ alpha dh es ist nun wellenlängenabhängig
//-> führe wellenlängen für licht ein
