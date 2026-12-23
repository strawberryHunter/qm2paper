# Test data

| Files | From |
|---|---|
| `gaussian16_*`, `orca5_*`, `orca6_*`, `nwchem7_*`, `psi4_*`, `xtb_*` | the `data` folder of [cclib](https://github.com/cclib/cclib) (BSD 3-Clause, below) |
| `quick_opt.out` | `test/saved/opt_hsoh_pbe0_def2svp.out` of [QUICK](https://github.com/merzlab/QUICK) (Mozilla Public License 2.0) |

The files are unchanged apart from their names and gzip.

| Here | In cclib/data |
|---|---|
| `gaussian16_ccsdt.log` | `Gaussian/basicGaussian16/water_ccsdt.log` |
| `gaussian16_d3.out` | `Gaussian/basicGaussian16/dvb_dispersion_bp86_d3zero.out` |
| `gaussian16_freq.out` | `Gaussian/basicGaussian16/dvb_ir.out` |
| `gaussian16_mp2.log` | `Gaussian/basicGaussian16/water_mp2.log` |
| `gaussian16_opt.out` | `Gaussian/basicGaussian16/dvb_gopt.out` |
| `gaussian16_smd.log` | `Gaussian/basicGaussian16/water_hf_solvent_smd.log` |
| `nwchem7_ccsdt.out` | `NWChem/basicNWChem7.0/water_ccsd(t).out` |
| `nwchem7_d3.out` | `NWChem/basicNWChem7.0/dvb_dispersion_bp86_d3zero.out` |
| `nwchem7_freq.out` | `NWChem/basicNWChem7.0/dvb_ir.out` |
| `nwchem7_opt.out` | `NWChem/basicNWChem7.0/dvb_gopt_ks.out` |
| `orca5_d3.out` | `ORCA/basicORCA5.0/dvb_dispersion_bp86_d3zero.out` |
| `orca5_freq.out` | `ORCA/basicORCA5.0/dvb_ir.out` |
| `orca5_uks.out` | `ORCA/basicORCA5.0/dvb_sp_un.out` |
| `orca6_ccsdt.out` | `ORCA/basicORCA6.0/water_ccsd_t.out` |
| `orca6_freq.out` | `ORCA/basicORCA6.0/dvb_ir.out` |
| `orca6_opt.out` | `ORCA/basicORCA6.0/dvb_gopt.out` |
| `orca6_smd.log` | `ORCA/basicORCA6.0/water_hf_solvent_smd.log` |
| `psi4_ccsdt.out` | `Psi4/basicPsi4-1.7/water_ccsd(t).out` |
| `psi4_d3.out` | `Psi4/basicPsi4-1.7/dvb_dispersion_bp86_d3zero.out` |
| `psi4_freq.out` | `Psi4/basicPsi4-1.7/dvb_ir_rks.out` |
| `psi4_opt.out` | `Psi4/basicPsi4-1.7/dvb_gopt_rks.out` |
| `xtb_freq.out` | `XTB/basicXTB6.6.1/dvb_ir/dvb_ir.out` |
| `xtb_opt.out` | `XTB/basicXTB6.6.1/dvb_opt/dvb_opt.out` |

## License of cclib

```
BSD 3-Clause License

Copyright (c) 2024, the cclib development team
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

* Redistributions of source code must retain the above copyright notice, this
  list of conditions and the following disclaimer.

* Redistributions in binary form must reproduce the above copyright notice,
  this list of conditions and the following disclaimer in the documentation
  and/or other materials provided with the distribution.

* Neither the name of the copyright holder nor the names of its
  contributors may be used to endorse or promote products derived from
  this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```
