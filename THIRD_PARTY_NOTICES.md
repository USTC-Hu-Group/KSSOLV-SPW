# Third-party notices

This distribution contains components with different licenses. The root BSD
license does not replace their original terms or copyright notices.

- KSSOLV MATLAB files whose headers identify the MIT License retain the original
  2016-2017 Yingzhou Li and Chao Yang notices. The MIT permission text is provided
  in [LICENSES/KSSOLV-MIT.txt](LICENSES/KSSOLV-MIT.txt). Other source files retain
  their own notices.
- HANSO and NLCG, under each implementation's `external/hanso2_2` and
  `external/nlcg1_0`, identify GPL version 3 in their source headers. Their source
  and `GPLver3.license` texts are retained.
- `src/potentialcalc/Vxc/VGCExchange/pbexsrF.F90` identifies Quantum ESPRESSO
  copyright and GNU GPL terms in its original header. The Fortran source is
  included alongside its Linux MEX binary in both implementations.
- `external/export_fig` and `external/findjobj` retain their respective BSD-style
  notices in `LICENSE` and `license.txt`.
- Pseudopotentials under `Shared/ppdata` retain their original `PP_INFO` headers.
  For example, the Schlipf-Gygi Si file identifies Creative Commons
  Attribution-ShareAlike 4.0 terms. Consult each file for its terms and requested
  scientific citation; the root source-code license does not relicense these data.
- The saved irrep tables are attributed to the
  [Bilbao Crystallographic Server](https://www.cryst.ehu.es/). The BCS readers
  retain the source and convention information in their headers.

MATLAB is an external proprietary runtime and is not included. Public Python
packages used for structural symmetry detection are installed separately and
retain their own licenses.
