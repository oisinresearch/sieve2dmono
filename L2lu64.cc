#include "L2lu64.h"
#include <math.h>
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <cstdint>    // int64_t

using std::cout;
using std::endl;
using std::fixed;
using std::setprecision;
using std::setw;
using std::flush;

float n = 0.51f;
float delta = 0.99f;
float nn = (n+0.5f) / 2.0f;
float dd = (delta+1.0f) / 2.0f;

void printbasis(int64_t* b, int d, int n, int pr, int w)
{
    for (int j = 0; j < d; j++) {
        for (int i = 0; i < n; i++) {
            cout << fixed << setprecision(pr) << setw(w) << b[j*n+i] << (i<n-1?",":"") << "\t";
        }
        cout << ";\\" << endl << flush;
    }
}

void int64L2(int64_t* borig, int d, int n, L2Workspace& ws)
{
    int dn = d*n;
    __int128* b  = ws.b.data();
    __int128* G  = ws.G.data();
    double* rr = ws.rr.data(); 
    double* uu = ws.uu.data();

    std::fill(ws.G.begin(), ws.G.end(), 0);

    // copy into b
    for (int i = 0; i < dn; i++) b[i] = borig[i];

    // compute Gram matrix exactly (Initial)
    for (int j = 0; j < n; j++) {
        for (int i = 0; i <= j; i++) {
            for (int l = 0; l < d; l++)
                G[j*n+i] += b[l*n+j] * b[l*n+i];
            G[i*n+j] = G[j*n+i];
        }
    }

    rr[0] = (double)G[0];
    int k = 1;

    while (k < n) {
        // compute rr[k][j]'s and uu[k][j]'s from G etc
        for (int i = 0; i <= k; i++) {
            rr[i*n+k] = (double)G[i*n+k];
            for (int j = 0; j < i; j++)
                rr[i*n+k] -= rr[j*n+k] * uu[j*n+i];
            uu[i*n+k] = rr[i*n+k] / rr[i*n+i];
        }

        // compute max |uu[k*n+j]| for j < k
        float max_val = (float)uu[0*n+k];
        for (int j = 0; j < k; j++)
            if (fabsf((float)uu[j*n+k]) > max_val)
                max_val = fabsf((float)uu[j*n+k]);

        if (max_val > nn) {
            for (int j = k-1; j >= 0; j--) {
                __int128 X = (__int128)floorf((float)uu[j*n+k] + 0.5f);
                
                if (X != 0) {
                    for (int i = 0; i < d; i++)
                        b[i*n+k] -= X * b[i*n+j];
                    
                    for (int i = 0; i < n; i++) {
                        __int128 dot = 0;
                        for (int l = 0; l < d; l++)
                            dot += b[l*n+i] * b[l*n+k];
                        G[k*n+i] = G[i*n+k] = dot;
                    }
                    
                    // update uu
                    for (int i = 0; i < j; i++)
                        uu[i*n+k] -= (double)X * uu[i*n+j];
                }
            }
            continue;
        }

        if (dd * rr[(k-1)*n+k-1] < rr[k*n+k] + uu[(k-1)*n+k]*uu[(k-1)*n+k] * rr[(k-1)*n+k-1]) {
            k++;
        }
        else {
            for (int i = 0; i < d; i++) {
                __int128 t = b[i*n+k-1];
                b[i*n+k-1] = b[i*n+k];
                b[i*n+k] = t;
            }
            
            for (int m = k-1; m <= k; m++) {
                for (int i = 0; i < n; i++) {
                    __int128 dot = 0;
                    for (int l = 0; l < d; l++)
                        dot += b[l*n+i] * b[l*n+m];
                    G[m*n+i] = G[i*n+m] = dot;
                }
            }
            
            // update rr[(k-1)*n+i] & uu[(k-1)*n+i]
            for (int i = 0; i <= k-1; i++) {
                rr[i*n+k-1] = (double)G[i*n+k-1];
                for (int j = 0; j < i; j++)
                    rr[i*n+k-1] -= rr[j*n+k-1] * uu[j*n+i];
                uu[i*n+k-1] = rr[i*n+k-1] / rr[i*n+i];
            }
            // update rr[k*n+i] & uu[k*n+i]
            for (int i = 0; i <= k; i++) {
                rr[i*n+k] = (double)G[i*n+k];
                for (int j = 0; j < i; j++)
                    rr[i*n+k] -= rr[j*n+k] * uu[j*n+i];
                uu[i*n+k] = rr[i*n+k] / rr[i*n+i];
            }

            k--;
            if (k < 1) k = 1;
        }
    }

    // write output
    for (int i = 0; i < dn; i++) borig[i] = (int64_t)b[i];
}

// d = dimension of lattice, n = number of basis vectors
void int64L2old(int64_t* borig, int d, int n, L2Workspace& ws)
{
    int dn = d*n;
    // No 'new' calls; use the vectors in ws
    __int128* b  = ws.b.data();
    __int128* G  = ws.G.data();
    double* rr = ws.rr.data(); // Note: Changed to double for the workspace type
    double* uu = ws.uu.data();

    // Subtle bug fix from your original: ensure G is zeroed before use
    std::fill(ws.G.begin(), ws.G.end(), 0);

    // copy into b
    for (int i = 0; i < dn; i++) b[i] = borig[i];

    // compute Gram matrix exactly
    for (int j = 0; j < n; j++) {
        for (int i = 0; i <= j; i++) {
            for (int l = 0; l < d; l++)
                G[j*n+i] += b[l*n+j] * b[l*n+i];
            G[i*n+j] = G[j*n+i];
        }
    }

    rr[0] = (double)G[0];
    int k = 1;

    while (k < n) {
        // compute rr[k][j]'s and uu[k][j]'s from G etc
        for (int i = 0; i <= k; i++) {
            rr[i*n+k] = (double)G[i*n+k];
            for (int j = 0; j < i; j++)
                rr[i*n+k] -= rr[j*n+k] * uu[j*n+i];
            uu[i*n+k] = rr[i*n+k] / rr[i*n+i];
        }

        // compute max |uu[k*n+j]| for j < k
        float max_val = (float)uu[0*n+k];
        for (int j = 0; j < k; j++)
            if (fabsf((float)uu[j*n+k]) > max_val)
                max_val = fabsf((float)uu[j*n+k]);

        if (max_val > nn) {
            for (int j = k-1; j >= 0; j--) {
                __int128 X = (__int128)floorf((float)uu[j*n+k] + 0.5f);
                for (int i = 0; i < d; i++)
                    b[i*n+k] -= X * b[i*n+j];
                
                // update G
                for (int m = 0; m < n; m++) {
                    for (int i = 0; i <= m; i++) {
                        G[m*n+i] = 0;
                        for (int l = 0; l < d; l++)
                            G[m*n+i] += b[l*n+i] * b[l*n+m];
                        G[i*n+m] = G[m*n+i];
                    }
                }
                // update uu
                for (int i = 0; i < j; i++)
                    uu[i*n+k] -= (double)X * uu[i*n+j];
            }
            continue;
        }

        if (dd * rr[(k-1)*n+k-1] < rr[k*n+k] + uu[(k-1)*n+k]*uu[(k-1)*n+k] * rr[(k-1)*n+k-1]) {
            k++;
        }
        else {
            for (int i = 0; i < d; i++) {
                __int128 t = b[i*n+k-1];
                b[i*n+k-1] = b[i*n+k];
                b[i*n+k] = t;
            }
            // update G
            for (int j = 0; j < n; j++) {
                for (int i = 0; i <= j; i++) {
                    G[j*n+i] = 0;
                    for (int l = 0; l < d; l++)
                        G[j*n+i] += b[l*n+i] * b[l*n+j];
                    G[i*n+j] = G[j*n+i];
                }
            }
            // update rr[(k-1)*n+i] & uu[(k-1)*n+i]
            for (int i = 0; i <= k-1; i++) {
                rr[i*n+k-1] = (double)G[i*n+k-1];
                for (int j = 0; j < i; j++)
                    rr[i*n+k-1] -= rr[j*n+k-1] * uu[j*n+i];
                uu[i*n+k-1] = rr[i*n+k-1] / rr[i*n+i];
            }
            // update rr[k*n+i] & uu[k*n+i]
            for (int i = 0; i <= k; i++) {
                rr[i*n+k] = (double)G[i*n+k];
                for (int j = 0; j < i; j++)
                    rr[i*n+k] -= rr[j*n+k] * uu[j*n+i];
                uu[i*n+k] = rr[i*n+k] / rr[i*n+i];
            }

            k--;
            if (k < 1) k = 1;
        }
    }

    // write output
    for (int i = 0; i < dn; i++) borig[i] = (int64_t)b[i];
}

void copysquareint64array(int64_t* src, int64_t* dest, int d)
{
    std::copy(src, src + d*d, dest);
}

void luinv(int64_t* b, int64_t* M, int d)
{
    // P*b = L*U
    // L*U*M = P*I
    // L*Y = P
    // U*M = Y
    // M = b^-1

    int d2 = d*d;
    int* P = new int[d2]();
    int64_t* L = new int64_t[d2];
    int64_t* U = new int64_t[d2];
    int64_t* Y = new int64_t[d2];
    for (int i = 0; i < d; i++) { 
        P[i] = i;
        L[i*d+i] = 1;
    }
    copysquareint64array(b, U, d);

    for (int i = 0; i < d-1; i++) {
        // find max entry in column i
        int jmax = i;
        for (int j = i; j < d; j++)
            if (abs(U[j*d+i]) > abs(U[jmax*d+i])) jmax = j;

        // swap row i and row jmax of U
        for (int j = 0; j < d; j++) {
            int64_t t = U[jmax*d+j];
            U[jmax*d+j] = U[i*d+j];
            U[i*d+j] = t;
        }
        int s = P[i];
        P[i] = P[jmax];
        P[jmax] = s;

        // swap row i and jmax of L up to diagonal
        for (int j = 0; j < i; j++) {
            int64_t t = L[jmax*d+j];
            L[jmax*d+j] = L[i*d+j];
            L[i*d+j] = t;
        }

        // reduce rows i+1...d
        for (int j = i+1; j < d; j++) {
            int64_t r = U[j*d+i]/U[i*d+i];
            L[j*d+i] = r;
            for (int k = i; k < d; k++)
                U[j*d+k] -= U[i*d+k] * r;
        }
    }
    
    // solve for Y in L*Y = P
    for (int i = 0; i < d; i++) {
        for (int j = 0; j < d; j++) {
            Y[j*d+i] = (i == P[j]);
            for (int k = 0; k < j; k++) {
                Y[j*d+i] -= Y[k*d+i]*L[j*d+k];
            }
        }
    }

    // solve for M in U*M = Y
    for (int i = 0; i < d; i++) {
        for (int j = d-1; j >= 0; j--) {
            M[j*d+i] = Y[j*d+i]/U[j*d+j];
            for (int k = d-1; k > j; k--) {
                M[j*d+i] -= M[k*d+i]*U[j*d+k]/U[j*d+j];
            }
        }
    }

    delete[] Y;
    delete[] U;
    delete[] L;
    delete[] P;
}

