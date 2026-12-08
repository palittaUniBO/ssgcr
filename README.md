# A class of low-rank short recurrences for nonsymmetric linear matrix equations

Version: 1

Copyright by Davide Palitta (University of Bologna), Catherine E. Powell (University of Manchester), and Valeria Simoncini (University of Bologna).

This software package has been developed using MATLAB, version 2022b. It is licensed under GPLv3 or later. See LICENSE for details. 

<b> Content </b> 

The package includes code for solving linear matrix equations using the <b> subspace generalized conjugate residual method </b> and the <b> subspace minimal residual method </b> developed and analysed in:

<UL>
<LI> D. Palitta, C. E. Powell, V. Simoncini, 
A class of low-rank short recurrences for nonsymmetric linear matrix equations. 
Accepted for publication in the SIAM Journal on Scientific Computing, November 2026. 
  <a href="https://arxiv.org/pdf/2605.01276"> ArXiv preprint 2605.01276</a>.
</UL>

The software can be used to reproduce some of the numerical experiments described in this manuscript.  

<b> Instructions </b> 

First, download the code (as one .zip file) and unpack the .zip file to produce the folder sscr-main. In MATLAB, navigate to this folder.

<UL>
<LI> To reproduce the results in Section 7.1 in Table 2 for the <b> convection-diffusion </b> problem, simply run the script <b> Test7_1_Conv_Diffusion2D.m </b>
<LI> To reproduce the results in lines 3 and 5 of Table 4 in Section 8.4 for the <b> stochastic Galerkin </b> problem (i.e., the cases with nq=462 and nq=2002), run the script <b> Test8_4_Stoch_Galerkin.m </b> </LI>

</UL>

To run the code, the following MATLAB toolboxes are also required:

<UL>
<LI> Signal Processing Toolbox - for the dct( ) routine used in our sketching algorithm.
<LI> Control System Toolbox - for the lyap( ) routine used as an inner preconditioner for the convection-diffusion test problem.
</UL>

<b> Citing Our Work </b> 

Please acknowledge our work by citing the above manuscript whenever you use the software provided here in your own research.

<b> Disclaimer </b> 

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
