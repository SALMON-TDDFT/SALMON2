# Literature RSH parameter library implementation plan

Goal: retain the adopted RSH method as an explicit `pbe0_rsh_file` choice and ship usable files for every available Table I entry.

The previously approved design and successful Si comparison already supply the native Fortran implementation. Ordinary PBE0/HSE06 remain selectable. Comparison-only rigid energy shifts never change GS or propagation. Keep immutable versioned table lookup, complete CSV values, and explicit per-material/per-column selector files; no automatic phase or missing-column substitution.

1. Extend the native literature test to read each distributed selector and compare epsilon, alpha and mu against both CSV copies; missing fitted values must have no distributed selector. Run it without the new library to prove it rejects missing records.
2. Add `samples/rsh_parameters/skone2016/parameters.csv`, all available selectors and a provenance/usage catalogue. Alpha is 1/epsilon_infinity, beta_SR is 0.25 and mu is in inverse bohr. Do not promise arbitrary alpha>beta finite-cell stability or unsupported magnetic RT.
3. Supply the validated Nr=12³/Nk=4³ Si inputs, preserving coordinate-orbit symmetry and learned ACE interval 16. GS retains empty states, RT propagates occupied states only.
4. Update developer/user manuals with explicit selection, table-source attribution, unchanged default, missing-material LDA/LSDA-W route and limits. Link the completed comparison as validation, not convergence evidence.
5. Before rebuilding test executables, run mandatory source audit; retain build guards; audit all application objects before running them. Run all four RSH tests and validate sample-input differences and the file catalogue. No production re-run or commit/push is requested.

## Verification and adopted interface

Completed 2026-12-02. The public choice is the existing `xc='pbe0'` plus
`pbe0_rsh_file`; no additional switch or implicit default change was needed.
The table library contains 23 CSV rows and 68 available-column selectors.
Native Fortran CTest reads every shipped selector and checks epsilon, alpha and
mu, and requires absent fitted entries to have no selector. Missing-library
run failed at STOP 13; after adding the library all four RSH cases passed,
including the two-rank coordinate-orbit test. Independent file-inventory/CSV
parity and completed-run input parity checks passed. Mandatory source and
application-object eigensolver audits passed before running the rebuilt probe.
No SALMON production executable or completed RT result was changed.

The Si reference inputs retain the adopted coordinate-orbit subgroup and
learned interval 16; they are identical to the completed run except for the
explicit library record filename. The user manual and developer documentation
now describe explicit RSH versus PBE0/HSE06 choice. Library records pin the
versioned compiled table, while CSV is a readable retained source record;
editing CSV alone is deliberately not a runtime parameter override.

GNU/Mac tests passed. Fujitsu compilation and Sphinx rendering were not run
for this packaging/test/documentation update. No new commit or push is claimed.
