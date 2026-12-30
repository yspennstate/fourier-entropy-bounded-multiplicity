# Fourier entropy of unions of subcubes with bounded overlap and of conjunctions with few spare clauses

[Paper (PDF)](main.pdf) · [LaTeX source](main.tex)

Let A be an event of probability 2^-t in the discrete cube and f = 1 - 2 1_A. The paper shows:

- if A is a union of m subcubes with no point in more than B of them, then H(f)/I(f) tends to 4 when t tends to
  infinity and sqrt(B) log(2 + m/B) = o(t);
- if A is the set of satisfying assignments of a conjunction of m clauses, then H(f)/I(f) <= 4 + 14 (m - t)/t.

H is the Fourier entropy in bits and I the total influence. The Fourier entropy-influence conjecture of Friedgut and
Kalai remains open. The results are not checked by a mathematician or a proof assistant.

## Checks

`python check.py` (Python 3 with NumPy) tests the inequalities on random examples in dimension at most 8. Its output
is in `check_out.txt`. No proof relies on it.
