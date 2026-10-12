# Numerical reproducibility checklist

- [ ] Verify file hash and sampling interval.
- [ ] Run `run_all` in MATLAB R2019b or later.
- [ ] Run `test_synthetic`. This is not manuscript data.
- [ ] For matching reference CSV only, run `test_reference_values` and ensure it prints PASS.
- [ ] Compare generated six figures with manuscript figures.
- [ ] Check 100 frozen random subsets (not a newly seeded Matlab RNG baseline).
- [ ] Report held-out pressure-trace interpolation, not image reconstruction or in-vivo findings.
- [ ] Confirm any dataset/reused-figure disclosure in related conference submissions.
