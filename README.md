# Toy-MD
This is a tiny repository with Python code to play with molecular
dynamics (MD) simulations. It can be extended for testing and
trying new algorithms or potentials. 

Disclaimer: the stuff in here is not suitable for production simulations.

Example for running:
% ./toy_md.py -h

This will give you the command line help for the script.

% cd carbon-dioxide

% ../toy_md.py -c co2.pdb -p params.txt
-f force_field.txt -w co2-output.pdb

And similar in the other directories.

The nonbonded interactions use a cut-off of 0.9 times half the smallest
box edge. By default the potentials are shifted such that both energy and
force go to zero at the cut-off, which conserves energy. The line

cutoff-scheme plain

in params.txt truncates the potentials instead, which makes the energy
jump when a pair crosses the cut-off.

Then open the resulting traj.pdb with a viewer of your choosing, but you can
use the simple PyMoL script for the purpose.

Enjoy Toy-MD!

# Tests
The tests check, among other things, that the forces are minus the
gradient of the energy, that energy is conserved without thermostat and
that the program runs. They need only Python and run on every push:

% python -m unittest discover -s tests -v

# MD related educational scripts
There are a few small scripts for educational purposes here as well.

* maxwell.py will generate a Maxwell-Boltzmann velocity distribution and plot it
* zwanzig.py will generate energy data sets and compute the Free energy according to the Zwanzig formula
  
