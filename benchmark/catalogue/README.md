# Fanobase zero-locus catalogue

`catalogue.jl` recomputes every quantum system of the Fanobase release
*Strongly Fano fourfolds as zero loci* (2026.12.18): 802 primary and 1,409
supplementary systems, 2,211 in all, over 164 ambient root systems. For each
it builds the presentation from its ZeroLocus62 label, calls
`small_quantum_multiplication`, and compares with the release:

- the regularized quantum period in degrees 0 to 100,
- the characteristic and minimal polynomials and Jordan blocks of `M(1)`,
- Novikov variables, anticanonical degrees, basis, pairing and every matrix
  coefficient.

Some released systems list identical or different ambient factors in another
order, or chose other Schubert representatives modulo the radical of the
pairing. The labeled fields are then compared after reordering the factors,
through the change of basis `P = G⁻¹ G_BS` (status `ok (factors permuted)`).

```sh
julia --project=benchmark/catalogue -e 'using Pkg; Pkg.instantiate()'
julia --project=benchmark/catalogue benchmark/catalogue/catalogue.jl \
  RELEASE_DIRECTORY results.tsv modular 4 3G
```

The arguments are the release directory (containing `data/` and
`additional-quantum/`), the output table, the algorithm, the number of worker
processes and their heap-size hint. An optional sixth argument selects systems
by a regular expression on `label/slot/presentation`, or by a file `@list`
of `label/slot` lines. The run resumes: systems already in the table are
skipped. Workers receive all systems of one root system together, so each
Dynkin type is compiled in one process only.

## Results

Apple M4 (10 cores, 32 GB), Julia 1.13.0, PartialFlagVarieties 0.4.0,
Semisimple 1.3.0, Nemo 0.54.2. Other jobs shared the host during the
later runs, so their wall times are upper bounds.

All 2,211 systems agree with the release in every field.
1,739 agree directly and 472 after reordering the ambient factors.

| Full catalogue, 4 workers | Wall | Compilation | Computation | Peak RSS per worker |
|:--|--:|--:|--:|--:|
| `:modular`, first version | 583 s | 1,087 s | 854 s | 3.3 GiB |
| `:modular`, lazy reduction and one metric inverse | 336 s | 459 s | 453 s | 2.3 GiB |
| same, with Semisimple.jl#26 and PartialFlagVarieties.jl#55 | 146 s | 9 s | 389 s | 2.5 GiB |
| `:modular` with associativity, released packages | 216 s | 424 s | 55 s | 2.1 GiB |
| same, with Semisimple.jl#26 and PartialFlagVarieties.jl#55 | 63 s | 9 s | 37 s | 2.2 GiB |

Compilation and computation are summed over workers. The matrix totals also
exclude decoding the labels and the comparison itself.

Repeated on the same day as the last row, the engine without associativity
took 120 s, of which 318 s computation summed over workers. The slowest
system went from 6.0 to 0.4 s, and `2070Z.62222wE` from 4.9 to 0.4 s.

The baseline is a sample of 21 primary systems at evenly spaced quantiles of
an estimated work measure, timed in one fresh process, including the
compilation each new Dynkin type triggers.

| Sample of 21 systems | `:trees` (default) | `:branches` | `:modular` |
|:--|--:|--:|--:|
| total time | > 1,538 s (stopped after 15) | 2,263 s | 37 s |
| allocated | > 196 GB | 384 GB | 7 GB |
| largest system `2070Z.62222wE` | not reached | 1,917 s | 5 s |

On a single warm process the four largest sampled systems take 0.4 to
4.8 s with `:modular` before associativity. Interpolating between the sampled quantiles,
`:branches` would need about 15 hours of single-core time for the 802
primary systems, roughly 40 hours for all 2,211, and `:trees` far longer.
