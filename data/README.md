# Recorded data

All CSV entries correspond to tables in the included manuscript. A blank comparison is represented by `--`, meaning the value was not computed for that table; it is not zero.

- `exact_densities_1_30.csv`: exact reduced fractions, their six-place decimal displays, the integer `L_t*d_t` (where `L_t = lcm(1,...,t)`), and the terminal state counts.
- `extended_densities.csv`: nine-place rounded displays of exact rational calculations. `D_t_minus_4_t` is the joint interval density. Odd columns are unconditional densities among all positive integers.
- `renewal_certificate.csv`: 12 recorded lower numerators with denominator `10^14` from Appendix B. `r0_times_360` is the lower endpoint in units of `1/360`.
- `t400_exact.json`: reduced fractions and cutoff state count from the completed `k=4` computation at `t=400`. The original exact results were retained from that run. An additional `k=5` cross-check at `t=400` was not completed; the two cutoffs were checked on smaller targets.

These are results of the analytic paper's finite computations, not a formal verification of the full asymptotic argument. The Monte Carlo data from the earlier manuscript are not included here.
