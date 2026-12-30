## Summary

- What changed and why?

## Verification Checklist

- [ ] Clean-room independence rule followed (zero shared code with `pulsar` or third-party simulators)
- [ ] `./scripts/check.sh full` passes
- [ ] Determinism preserved (`--threads 1` == `--threads 16`)
- [ ] `docs/` updated if CLI flags, presets, or schemas changed
