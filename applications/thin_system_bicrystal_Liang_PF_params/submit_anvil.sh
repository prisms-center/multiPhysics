#! /bin/bash

#SBATCH -J prisms_mp_singletwin
#SBATCH -o prisms_mp_%j_stdout.txt
#SBATCH -e prisms_mp_%j_stderr.txt
#SBATCH -A MSS160003
#SBATCH -p wholenode
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH -t 3:00:00
#SBATCH --mail-user=dmontiel@umich.edu
#SBATCH --mail-type=all

module list
pwd
date

#Creating target directory on scratch and copying files into it
locdir=${PWD##*/}
targpath=$SCRATCH
fulltargpath=$targpath/$locdir

echo "Target path = ${fulltargpath}"
mkdir $fulltargpath
cp *.cc $fulltargpath
cp *.h $fulltargpath
cp main $fulltargpath
cp parameters.prm $fulltargpath
cp *.txt $fulltargpath

cd $fulltargpath
srun -n $SLURM_NTASKS ./main parameters.prm

echo "Done, at:"
date



