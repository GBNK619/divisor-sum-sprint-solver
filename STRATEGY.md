# Strategy

The task is exact divisor sums sigma(X) for up to 128 integers below
2^62 under a tight per-test CPU cap, so the whole design is about
factoring 62-bit numbers as cheaply as Python allows and never doing
work a C-implemented primitive can do instead.

## Stripping small factors with primorial gcd chunks

Smooth composites and powers should cost almost nothing. Factors of 2
are removed with a lowest-set-bit trick and factors of 3 by direct
division. Every other prime up to 1000 is packed, at import time, into
chunks whose product stays below 2^62. One gcd against a chunk product
then replaces dozens of individual trial divisions, and the gcd value
itself reveals exactly which primes in the chunk divide the remaining
cofactor, so only those are divided out (with multiplicity). A number
that is entirely 1000-smooth is fully factored by this stage alone.

## Finishing the cofactor

After stripping, every prime factor of the cofactor exceeds 1000, which
buys two shortcuts: a cofactor (or any later factor node) at or below
10^6 must be prime, and primality of larger nodes is settled by
deterministic Miller-Rabin using the known seven-base set that is exact
for all integers below 2^64. The modular exponentiations run in C via
the built-in three-argument pow, so certifying a large prime is cheap
and no probabilistic error is possible in the input range.

Composite nodes first get a perfect-square check with the integer
square root. This resolves prime squares and even-exponent prime
powers immediately, cases where Pollard Rho would otherwise walk
roughly the square root of the hidden prime.

Genuinely hard composites — chiefly semiprimes with both factors large —
go to Brent's variant of Pollard Rho. Brent's cycle search roughly
halves the polynomial evaluations versus Floyd's, and differences are
accumulated into a running product so a single gcd is taken per batch
of 128 steps instead of one per step; the inner loop is just a square,
an add, a multiply, and a reduction modulo n. If a batch gcd collapses
to n itself, that batch is replayed step by step to isolate the factor,
and if even that fails the polynomial is discarded. Start points and
polynomial constants come from a splitmix64 stream seeded by the number
being factored, making every run deterministic while still behaving
like random polynomials across different inputs. Found factors are
pushed on an explicit stack and processed the same way until every leaf
is prime.

## Sigma, caching, and I/O

Prime exponents accumulate in a dictionary across all stages, and sigma
is the multiplicative product over prime powers, using the closed form
for exponents above one and the trivial p + 1 otherwise. Results are
cached per distinct X, so repeated values in a test are free. Input is
parsed by splitting the raw bytes and mapping the built-in int over the
tokens, output is a single joined string with a trailing newline, and
the only imports are os, sys, and two functions from math, keeping
interpreter startup and import time minimal. Input files are discovered
in the configured input directory (environment override, else /input)
with matching .out files written to the output directory, falling back
to stdin/stdout when no input file exists.

Validation: grade-local dev pack 100/100, 4/4 cases (ex1, ex2, p1, p2-full).
