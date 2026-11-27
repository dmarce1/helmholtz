# Timmes Helmholtz EOS provenance

Source author: F. X. Timmes. Retrieved 2026-11-23 from the author's
[stellar EOS page](https://cococubed.com/code_pages/eos.shtml), using
[helmholtz.tbz](https://cococubed.com/codes/eos/helmholtz.tbz).

The unmodified Fortran source and include files are preserved under
`third_party/timmes/`; the original table is `data/helm_table.dat`. Generated
`src/embedded/*.cpp` files encode exactly the same table as binary64 hexadecimal
literals. The C++ kernel is a translation of the active `helmeos` routine and
electron-table reader, with immutable storage and explicit C++ error handling.
The unused ion-table reader and demonstration printer are retained in the
original source, not added to the production API.

The upstream archive does not include a standalone license file. No new license
is asserted for the upstream code or data by this translation. The author's page
asks users of the code or modified versions to cite the relevant publications
and offer coauthorship where appropriate.

Reference: F. X. Timmes and F. D. Swesty (2000), *The Accuracy, Consistency, and
Speed of an Electron–Positron Equation of State Based on Table Interpolation of
the Helmholtz Free Energy*, ApJS 126, 501–516. See the author's
[thermodynamics research page](https://cococubed.com/research_pages/thermodynamics.shtml).
The source also identifies Yakovlev & Shalybkov (1989) for its Coulomb fits.

SHA-256 checksums:

```text
fc55ca3b188598ed19f9dbf63bacf1033676a22d2065f420b67375a493b91eeb  helmholtz.tbz
c9a57c26c6fd2b2b378b9d5295ca1214022f6fec6289d038b47bf8c8938881a1  data/helm_table.dat
e23a6603e8963301e27c3e98e54fc589c63f0e07873a95635bbd664d5f884501  third_party/timmes/helmholtz.f90
bb6089c86b183d119a8e03ec5d893626e8a4a2f168bb201a09060a4996fc8ab1  third_party/timmes/const.dek
1f08d2f763af0e921e97cacb255e4e2f58cb2f926e464e85fc8e305aadd34a31  third_party/timmes/helm_table_storage.dek
a76e72e174aa1440a2c8321968313f98f8d2cb8f488deb4283e3a2785058d427  third_party/timmes/vector_eos.dek
e62d95098f636eb3d90871f3e1f07f462f184af4557a23cfdf3d7228a723b2ea  third_party/timmes/implno.dek
4464b854adade72a7ebd4c222fed3fa05d6e5ab98513aa7249b8697abf8cda7e  third_party/timmes/README
```
