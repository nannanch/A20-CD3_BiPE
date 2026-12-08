Minimization 1 of 4: water, hydrogens and ions, solute heavy atoms restrained
&cntrl
 imin=1,					! turn on minimization
 ncyc=1000,					! number of steepest descent steps
 maxcyc=10000,					! total number of minimization cycles
 ntmin=1,					! steepest descent for ncyc steps, then conjugate gradient
 ntx=1,						! coordinates, but no velocities, will be read
 cut=10.0,					! non-bonded cutoff (Angstrom); PME electrostatics beyond
 ntwx=500,					! coordinates written every ntwx steps
 ntpr=50,					! print out energy information every ntpr steps
 ioutfm=1,					! use binary NetCDF trajectory format (better)
 iwrap=0,					! no wrapping will be performed
 ntxo=1,					! ASCII restart file
 ntr=1,						! restraints turn on
 restraint_wt=25.0,				! kcal/mol/A**2 restraint force constant
 restraintmask='!(:WAT,Na+,Cl-  | @H=)',	! @H=: any atom name starting with H
 nmropt=0
/
