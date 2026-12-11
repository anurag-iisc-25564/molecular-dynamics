Potential files for Chapters 13-15
==================================
Cu_u3.eam   EAM potential for copper (Foiles, Baskes & Daw, Phys. Rev. B 33, 7983, 1986).
            It ships with every LAMMPS installation (folder "potentials").

Get it in one of three ways:
  1. run   bash ../../setup/download_resources.sh   (downloads it into this folder), or
  2. copy it from your LAMMPS installation, e.g.
        cp $CONDA_PREFIX/share/lammps/potentials/Cu_u3.eam .      (conda)
        cp /usr/share/lammps/potentials/Cu_u3.eam .               (Ubuntu apt), or
  3. download it by hand from
        https://raw.githubusercontent.com/lammps/lammps/develop/potentials/Cu_u3.eam
