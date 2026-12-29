This repository contains the a prototype implementation of NuFI for the BGK and Vlasov-Maxwell-BGK equation. The code is written in Matlab R2026b.  

Each script represents a separate method:
1) NuFI with fully trapezoidal time discretization. (2nd order in time, but time-step restricted)
2) NuFI with right-end point approximation for the frequency and linear interpolation of the Maxwellian along characteristics. (1st order in time, no restriction)
3) NuFI with trapezoidal frequency approximation and linear interpolation of the Maxwellian along characteristics. (2nd order in time, technically time-step 
                                                                                                            restricted, but practically on par with 2nd approach)
4) DVM with 2nd order MUSCL FV in phase-space, SSP-RK2 in time. (CFL: dt < 0.8 dx/vmax)

There are also implementations for 1x3v for all approaches which by default use the Couette Flow as test case.
For Vlasov-Maxwell only the 3rd NuFI approach was implemented.
All scripts are standalone and produce their own plots. There is also the option to give an external set of parameters, which can 
be used to run several test cases together and collectively produce data and plots. For this an example is given under 'Plotting_Example' for the
relaxation test case.

You should have received a copy of the GNU General Public License along with NuFI-BGK; see the file LICENSE. If not, see https://www.gnu.org/licenses/. 
For licensing arrangements permitting redistribution under proprietary terms, please contact the copyright holder(s).


If you use this software in scientific work, please cite either the corresponding NuFI-BGK publication:

@unpublished{Wilhelm2026NuFIBGK,
    author = {Wilhelm, Rostislav-Paul and
              Oblapenko, Georgii and
              Bacchini, Fabio},
    title  = {Memory-efficient while accurate simulation of the Vlasov--Maxwell--BGK system},
    year   = {2026},
    note   = {Preprint, arXiv identifier pending}
}

and this software repository.



