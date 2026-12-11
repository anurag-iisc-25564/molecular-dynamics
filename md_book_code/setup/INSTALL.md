# Installing everything (summary of Chapter 2)

1. **Windows only:** install WSL2 with Ubuntu (PowerShell as administrator: `wsl --install`),
   restart, open "Ubuntu" from the Start menu and do all the steps below inside it.
2. Install Miniforge (a small conda) from https://conda-forge.org/download/
   - Linux / WSL: `bash Miniforge3-Linux-x86_64.sh`
   - macOS: `bash Miniforge3-MacOSX-arm64.sh` (Apple silicon) or `...-x86_64.sh` (Intel)
3. Create the book's environment (5-15 minutes):
   `conda env create -f setup/environment.yml`
4. Every time you open a new terminal: `conda activate mdbook`
5. Check: `bash setup/check_install.sh`
6. Get the outside files once: `bash setup/download_resources.sh`

Alternatives: Ubuntu/Debian `sudo apt install lammps gromacs`; on a cluster `module load lammps gromacs`.
