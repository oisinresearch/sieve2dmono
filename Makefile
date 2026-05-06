all:
	g++ -o sieve2dmono sieve2dmono.cc mpz_poly.cc L2lu64.cc factorsmall.cc intpoly.cc -lquadmath -fext-numeric-literals -std=c++11 -fopenmp -O3 -lgmp -lgmpxx -mavx2 -march=znver2 
	g++ -o makesievebasemono makesievebasemono.cc intpoly.cc mpz_poly.cc factorsmall.cc -std=c++11 -fopenmp -O3 -lgmp -lgmpxx

debug:
	g++ -o sieve2dmono sieve2dmono.cc mpz_poly.cc L2lu64.cc factorsmall.cc intpoly.cc -lquadmath -fext-numeric-literals -std=c++11 -fopenmp -O0 -g -lgmp -lgmpxx -mavx2 -march=znver2 
	g++ -o makesievebasemono makesievebasemono.cc intpoly.cc mpz_poly.cc factorsmall.cc -std=c++11 -fopenmp -O0 -g -lgmp -lgmpxx

clean:
	rm -f sieve2dmono
	rm -f makesievebasemono
