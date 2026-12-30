# Assembly and audit — 30 December 2026

## Changes relative to 2026.12.15-rc1

- Restored the three missing inputs from the newly supplied ZIPs, using the original assembly helper and expected SHA-256 hashes:
  - `dnos_dpc_proneural_numba(2).zip`: paper-like checkpoints.npz (155,375,401 bytes)
  - `TuringP_05_22(2).zip`: original CA state input archive (48,424,164 bytes)
  - `TuringP_05_29(2).zip`: original CA state input archive (27,121,067 bytes)
- Retained every manifest-listed original member, including legacy notebooks, unmodified.
- Added a repository-facing README, citation metadata, recheck environment, integrity verifier and Git LFS settings, and the exact current manuscript spectral PNGs.
- Retained the original release documentation, including older status wording; the root README supersedes it for current assembly status and updated codec wording. The original SHA-256 source manifest is unchanged.
- Added verification logs from a new audit of the recovered evidence. The environment did not contain Numba, so no full proneural simulation or smoke simulation was run; the analysis metrics and plotting were verified with the installed scientific Python dependencies. No scientific code was rewritten.
- The complete package is intended for initial private GitHub import. Public licensing and the two historical workflow gaps require author follow-up.

## Audit scope

The original manifest checks all 147 entries. The new repository manifest covers the complete distributed tree excluding itself. S2, S3, S5 and S7 numerical reruns reuse the exact historical saved inputs. The Drosophila sample uses a fixed seed (20261230), six runs per genotype, all 11 checkpoints and all five species/multichannel descriptors (1,320 records). Absolute differences are recorded in the logs. No fresh parameter sweep was claimed.
