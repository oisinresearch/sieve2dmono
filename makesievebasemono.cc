#include <stdint.h>
#include <iostream>
#include <iomanip>
#include <gmpxx.h>
#include "intpoly.h"
#include <math.h>
#include <fstream>
#include <ctime>
#include <cstring>
#include <omp.h>
#include "mpz_poly.h"
#include <sstream>
#include <algorithm>

using std::cout;
using std::endl;
using std::flush;
using std::string;
using std::ifstream;
using std::fixed;
using std::scientific;
using std::setprecision;
using std::sort;
using std::to_string;
using std::hex;
using std::stringstream;
using std::max;
using std::cerr;

void load_poly(const char* filename, mpz_t* f0_coeffs, int &deg_f0) {
    deg_f0 = 0;
    for (int i = 0; i < 20; i++) mpz_init_set_ui(f0_coeffs[i], 0);

    ifstream file(filename);
    if (!file.is_open()) {
        cerr << "Error: Could not open poly file: " << filename << endl;
        exit(1);
    }

    string line;
    while (getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;
        size_t colon = line.find(':');
        if (colon == string::npos) continue;

        string key = line.substr(0, colon);
        string val_str = line.substr(colon + 1);
        val_str.erase(0, val_str.find_first_not_of(" \t"));

        if (key[0] == 'c') {
            int idx = stoi(key.substr(1));
            if (idx >= 0 && idx < 20) {
                mpz_set_str(f0_coeffs[idx], val_str.c_str(), 10);
                deg_f0 = max(deg_f0, idx);
            }
        }
    }
}

int main(int argc, char** argv)
{
    if (argc != 5) {
        cout << "usage: ./makesievebasemono polyfile.monopoly sbb sievebasefile t" << endl;
        return 0;
    }

    bool verbose = true;
        
    if (verbose) cout << endl << "Reading input polynomial in file " << argv[1] << "..." << flush;
    mpz_t* fpoly = new mpz_t[20];
    int degf;
    load_poly(argv[1], fpoly, degf);    
    if (verbose) cout << endl << "Complete.  Degree f0 = " << degf << "." << endl;

    int t = atoi(argv[4]);
    if (verbose) cout << endl << "Starting sieve of Eratosthenes for small primes..." << endl;
    int64_t fbb = 1<<21;
    if (argc >=3) fbb = strtoll(argv[2], NULL, 10);
    int64_t max_val = fbb;
    char* sieve = new char[max_val+1]();
    int64_t* primes = new int64_t[max_val]; 
    int64_t imax = sqrt(max_val);
    for (int64_t j = 4; j <= max_val; j += 2) {
        sieve[j] = 1;
    }
    for (int64_t i = 3; i <= imax; i += 2) {
        if(!sieve[i])
            for (int64_t j = i*i; j <= max_val; j += 2*i)
                sieve[j] = 1;
    }
    int64_t nump = 0;
    for (int64_t i = 2; i <= max_val-1; i++)
        if (!sieve[i])
            primes[nump++] = i;
    if (verbose) cout << "Complete." << endl;

    std::clock_t start; double timetaken = 0;
    mpz_t r0; mpz_init(r0);
    int64_t* s0 = new int64_t[degf * nump]();
    int64_t* sieves0 = new int64_t[degf * nump]();
    int* num_s0modp = new int[nump]();
    int64_t* sievep0 = new int64_t[nump]();
    int* sievenum_s0modp = new int[nump]();
    int64_t itenpc0 = nump / 10;
    int64_t itotal = 0;

    if (verbose) cout << endl << "Constructing factor base with " << t << " threads." << endl;
    start = clock();
    #pragma omp parallel num_threads(t)
    {
        mpz_t rt; mpz_init(rt); 
        int id = omp_get_thread_num();
        int64_t* stemp0 = new int64_t[degf];
        int64_t* fp = new int64_t[degf+1]();

    #pragma omp for schedule(dynamic)
        for (int64_t i = 0; i < nump; i++) {
            int64_t p = primes[i];
            for (int j = 0; j <= degf; j++) fp[j] = mpz_mod_ui(rt, fpoly[j], p);
            int degfp = degf; 
            while (degfp > 0 && fp[degfp] == 0) degfp--;
            int nums0 = 0;
            if (degfp > 0) nums0 = polrootsmod(fp, degfp, stemp0, p);
            num_s0modp[i] = nums0;
            for (int j = 0; j < nums0; j++) s0[i*degf + j] = stemp0[j];

    #pragma omp atomic
            itotal++;
            if (itotal % itenpc0 == 0) {
    #pragma omp critical
                if (verbose) cout << "[" << (int)(100 * (double)itotal / nump) <<
                    "%]\tConstructing factor base..." << endl;
            }                
        }

        delete[] fp;
        delete[] stemp0;
        mpz_clear(rt);
    }
    timetaken = ( clock() - start ) / (double) CLOCKS_PER_SEC / t;
    start = clock();
    int64_t k0 = 0;
    for (int64_t i = 0; i < nump; i++) {
        int nums0 = num_s0modp[i];
        if (nums0 > 0) {
            sievep0[k0] = primes[i];
            for (int j = 0; j < nums0; j++) sieves0[k0*degf + j] = s0[i*degf + j];
            sievenum_s0modp[k0++] = nums0;
        }
    }
    timetaken += ( clock() - start ) / (double) CLOCKS_PER_SEC;
    if (verbose) cout << "Complete.  Time taken: " << timetaken << "s" << endl;
    if (verbose) cout << "There are " << k0 << " factor base primes on side 0." << endl;

    cout << "Writing output file..." << endl;
    start = clock();
    FILE* out;
    out = fopen(argv[3], "w+");
    fprintf(out, "%ld\n", fbb);
    fprintf(out, "%ld\n", k0);
    for (int i = 0; i < k0; i++) {
        fprintf(out, "%ld", sievep0[i]);
        for (int j = 0; j < sievenum_s0modp[i]; j++)
            fprintf(out, ",%ld", sieves0[i*degf + j]);
        fprintf(out, "\n");
    }
    fclose(out);
    timetaken += ( clock() - start ) / (double) CLOCKS_PER_SEC / t;
    if (verbose) cout << "Complete.  Time taken: " << timetaken << "s" << endl;

    delete[] sievenum_s0modp;
    delete[] sievep0;
    delete[] num_s0modp;
    delete[] s0;
    mpz_clear(r0);
    delete[] primes;
    delete[] sieve;
    for (int i = 0; i < 20; i++) {
        mpz_clear(fpoly[i]);
    }
    delete[] fpoly;

    return 0;
}
