## What and why

<!-- What does this change, why, and how did you check it? -->

## Changelog entry

<!--
One line for CHANGELOG.md, written for a user of the library, or "None" for a
change no user can see (tests, CI, internal refactoring). The maintainers
edit and place it.
-->

## Compatibility

<!--
Your best guess; the maintainers make the final classification
(RELEASING.md). Tick one.
-->

- [ ] No user-visible change
- [ ] Compatible fix or improvement (patch)
- [ ] Compatible addition or deprecation (minor)
- [ ] Needs downstream code or tuning to change (major)

Can this move calibration estimates, convergence behaviour, outlier/glitch
rejection, or Cortex-M flash/stack figures? If so, which configurations
(`TRICAL_WIDE_TYPE`, `TRICAL_NO_LIBM`) are affected, by how much, and how was
it checked?

<!-- "No", or the details. -->

## Checks

- [ ] Host unit tests pass in both `TRICAL_WIDE_TYPE=double` and `float` (with and without `TRICAL_NO_LIBM`)
- [ ] `sfwa/qa` gates pass (100% MC/DC coverage, strict MISRA-C:2012, traceability, Cortex-M7 QEMU)
- [ ] Python bindings tests pass (`python -m unittest discover python/test`)
- [ ] User-visible changes are documented (README, `docs/safety_manual.md`, or header comments)
