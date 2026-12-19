#!/bin/bash

# THIS RUN SCRIPT IS USED AS A UNIT TEST SO PLEASE
# DO NOT UPLOAD ANY MODIFIED VERSIONS TO SVN UNLESS
# TO UPDATE THE TEST.

# Submit with sbatch command

#SBATCH -t 168:00:00
#SBATCH -J bpti-cut3

#c__SBATCH --mail-user=anil.kurut@teokem.lu.se
#c__SBATCH --mail-type=END

# - Get exclusive access to whole node (16 cores on alarik)
#c__SBATCH --exclusive

# - Number of cores
#SBATCH -n 4

# - Number of nodes
#SBATCH -N 1

if [ "$SNIC_RESOURCE" == "alarik" ]
then
  module add openmpi/gcc
  cd $SLURM_SUBMIT_DIR
fi

source_tests_dir="`dirname $0`"
#cp -f $source_tests_dir/manybody.test . 2> /dev/null
#cp -f $source_tests_dir/manybody.state state 2> /dev/null

function mkinput() {
echo '
{
"processes" :
{
"H-Asp" : { "bound":"HASP" , "free":"ASP" , "pKd":4.0  , "pX":'$pH' },
"H-Ctr" : { "bound":"HCTR" , "free":"CTR" , "pKd":2.6  , "pX":'$pH' },
"H-Glu" : { "bound":"HGLU" , "free":"GLU" , "pKd":4.4  , "pX":'$pH' },
"H-His" : { "bound":"HHIS" , "free":"HIS" , "pKd":6.3  , "pX":'$pH' },
"H-Arg" : { "bound":"HARG" , "free":"ARG" , "pKd":12.0 , "pX":'$pH' },
"H-Ntr" : { "bound":"HNTR" , "free":"NTR" , "pKd":7.5  , "pX":'$pH' },
"H-Cys" : { "bound":"HCYS" , "free":"CYS" , "pKd":10.8 , "pX":'$pH' },
"H-Tyr" : { "bound":"HTYR" , "free":"TYR" , "pKd":9.6  , "pX":'$pH' },
"H-Lys" : { "bound":"HLYS" , "free":"LYS" , "pKd":10.4 , "pX":'$pH' },
"K1"    : { "bound":"H3PO4", "free":"H2PO4","pKd":2.12,  "pX":'$pH' },
"K2"    : { "bound":"H2PO4", "free":"HPO4", "pKd":7.21,  "pX":'$pH' },
"K3"    : { "bound":"HPO4",  "free":"PO4",  "pKd":12.67, "pX":'$pH' }
},

"atomlist" :
{
"H3PO4":  { "q":0,  "r":2.0 },
"H2PO4":  { "q":-1, "r":2.0 },
"HPO4" :  { "q":-2, "r":2.0 },
"PO4"  :  { "q":-3, "r":2.0 },
"BPTI" :  { "q":7.3, "r":12.29 },
"Na"   :  { "q": 1, "r":1.9, "mw":22.99 },
"Cl"   :  { "q":-1, "r":1.7, "mw":35.45 },
"I"    :  { "q":-1, "r":2.0, "mw":1 },
"SCN"  :  { "q":-1, "r":2.0, "mw":1 },
"ASP"  :  { "q":-1, "r":3.6, "mw":110 },
"HASP" :  { "q":0,  "r":3.6, "mw":110 },
"LASP" :  { "q":2,  "r":3.6, "mw":110 },
"CTR"  :  { "q":-1, "r":2.0, "mw":16 },
"HCTR" :  { "q":0,  "r":2.0, "mw":16 },
"GLU"  :  { "q":-1, "r":3.8, "mw":122 },
"HGLU" :  { "q":0,  "r":3.8, "mw":122 },
"LGLU" :  { "q":2,  "r":3.8, "mw":122 },
"HIS"  :  { "q":0,  "r":3.9, "mw":130 },
"HHIS" :  { "q":1,  "r":3.9, "mw":130 },
"NTR"  :  { "q":0,  "r":2.0, "mw":14 },
"HNTR" :  { "q":1,  "r":2.0, "mw":14 },
"TYR"  :  { "q":-1, "r":4.1, "mw":154 },
"HTYR" :  { "q":0,  "r":4.1, "mw":154 },
"LYS"  :  { "q":0,  "r":3.7, "mw":116 },
"HLYS" :  { "q":1,  "r":3.7, "mw":116 },
"CYS"  :  { "q":-1, "r":3.6, "mw":103 },
"HCYS" :  { "q":0,  "r":3.6, "mw":103 },
"ARG"  :  { "q":0,  "r":4.0, "mw":144 },
"HARG" :  { "q":1,  "r":4.0, "mw":144 },
"ALA"  :  { "q":0,  "r":3.1, "mw":66 },
"ILE"  :  { "q":0,  "r":3.6, "mw":102 },
"LEU"  :  { "q":0,  "r":3.6, "mw":102 },
"MET"  :  { "q":0,  "r":3.8, "mw":122 },
"PHE"  :  { "q":0,  "r":3.9, "mw":138 },
"PRO"  :  { "q":0,  "r":3.4, "mw":90 },
"TRP"  :  { "q":0,  "r":4.3, "mw":176 },
"VAL"  :  { "q":0,  "r":3.4, "mw":90 },
"SER"  :  { "q":0,  "r":3.3, "mw":82 },
"THR"  :  { "q":0,  "r":3.5, "mw":94 },
"ASN"  :  { "q":0,  "r":3.6, "mw":108 },
"GLN"  :  { "q":0,  "r":3.8, "mw":120 },
"GLY"  :  { "q":0,  "r":2.9, "mw":54 }
}
}
' > manybody.json

echo "
atomlist               manybody.json
eq_processfile         manybody.json
loop_macrosteps        10
loop_microsteps        $micro

temperature            293     # Kelvin
epsilon_r              80      # Water dielectric const
dh_ionicstrength       $salt   # mol/l
dh_cutoff              $cut_i2i
g2g_cutoff             $cut_g2g
lj_cutoff              $cut_i2i
lj_eps                 $ljeps    # kT

monopole_charge        $Zp
monopole_radius        $Rp

cuboid_len             $boxlen # Box side length Angstrom
npt_P                  0       # mM
npt_dV                 0       # log(dV)

transrot_transdp       $dp     # Molecular translation parameter
transrot_rotdp         $dprot  # Molecular rotation parameter
transrot_runfraction   1
swapmv_runfraction     0.2     # Proton titration run fraction

qmin                   0.05
qmax                   0.4
dq                     0.005

# Molecular species - currently only two different kinds
molecule1_N            $Np
molecule1              ../bpti.aam
molecule2_N            0
molecule2              ../bpti.aam

# Atomic species - add up to ten.
tion1                  Na
nion1                  0
dpion1                 10

tion2                  Cl
nion2                  0
dpion2                 10

test_stable            yes
test_file              manybody.test
" > manybody.input
}

# Executable
exe=$HOME/github/faunus/src/examples/manybody
# Protein charge (approximate, for counter ion calc.)
Zp=7.0
# Protein max radius used for cutoff determination
Rp=17.
# Number of protein molecules in simulation
Np=500

# Number of Debye lengths before interaction cut-off
Dcut=5

# Lennard-Jones epsilon
for ljeps in 0.05 0.075 1.0 0.025
do
  # Protein concentration [mol/l]
  for Cp in 0.001496 0.006122 0.0155
  do
    if [ "${Cp}" = "0.001496" ]; then dp=80; dprot=6; fi
    if [ "${Cp}" = "0.006122" ]; then dp=60; dprot=3; fi
    if [ "${Cp}" = "0.0155" ]; then dp=40; dprot=1.5; fi

    # Calc. simulation volume [aa^3]
    V=`python -c "print $Np/(1e-27*6.022e23*${Cp})"`
    boxlen=`python -c "print $V**(1/3.)"`
    # Calc. counter ion contribution to ionic strength
    salt=`python -c "print 0.5*$Zp*$Cp"`
    # Calc. Debye length and cutoff (3xDebye length)
    D=`python -c "from math import sqrt; print 3.04/sqrt($salt)"`
    cut_i2i=`python -c "print $Dcut*$D"`
    cut_g2g=`python -c "print 2*$Rp+$cut_i2i"`

    for pH in 4.1
    do
      rm state
      prefix="pH${pH}-N${Np}-Cp${Cp}-cut${Dcut}-eps${ljeps}"
      micro=1000
      mkinput
      mpiexec $exe > $prefix.eq

      micro=10000
      mkinput
      mpiexec $exe > $prefix.out

      mv confout.pqr $prefix.pqr
      cp state $prefix.state
      mv debye.dat $prefix.debye
      mv rdf_p2p.dat $prefix.rdf
      mv manybody.input $prefix.input
      mv cm.xyz $prefix.cm.xyz
      mv energy.dat $prefix.energy
    done
  done
done

