# Security Policy

## Supported Versions

Security fixes are provided for the latest minor release series:

| Version | Supported |
|---|---|
| `0.2.x` (latest) | Yes |
| `< 0.2.0` | No |

## Reporting a Vulnerability

**Do not open a public GitHub issue for security vulnerabilities.**

Report vulnerabilities privately through GitHub Security Advisories:

- <https://github.com/berntpopp/pulsar-sim/security/advisories/new>

Please include:

- The `pulsar-sim` version (`pulsar-sim --version`), plus the git commit SHA (`git rev-parse --short HEAD`) if built from source.
- A minimal input or command that reproduces the issue (for example, malformed FASTA/FASTQ/GTF/VCF/SAM/BAM/TOML inputs causing out-of-bounds access, memory exhaustion, or path traversal).
- Your assessment of impact.

Maintainers aim to acknowledge private reports within 7 days and coordinate a fix and disclosure timeline with the reporter.

## Scope Note

`pulsar-sim` is research software and is not certified for clinical diagnostic use. Do not attach identifiable patient data to vulnerability reports.
