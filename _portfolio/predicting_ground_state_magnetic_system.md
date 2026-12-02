---
title: "Spin-Polarized DFT in Quantum ESPRESSO & ASE: Predicting Magnetic Ground States (Bulk Iron Tutorial)"
excerpt: "Step-by-step tutorial on running spin-polarized vs. non-spin-polarized DFT variable-cell relaxations (vc-relax) of bulk BCC iron using ASE and Quantum ESPRESSO, setting initial magnetic moments, and extracting converged magnetization."
collection: portfolio
permalink: /tutorials/spin-polarized-dft-quantum-espresso-ase-bulk-iron/
date: 2026-12-02
tags:
  - Quantum ESPRESSO
  - ASE
  - Spin-Polarized DFT
  - Magnetic Materials
  - Bulk Iron
  - Computational Materials Science
---


It is mostly neccessary to be able to predict the correct ground states for magnetic systems. Without this, the ground state lattice constant, 0K DFT energy and other information typically obtained from a DFT calculation might not represent the true ground state of the system we are working on. This notebook details how to specify initial magnetic moments to a system we hope could be magnetic from the start. 

There are two ways to confirm this. First we run a spin polarized DFT calculation where we specify the initial magnetic moment and allow the system to converge to its true magnetic ground state. Then we also run a second calculation where we do not specify the initial magnetic moment. 

Then we will compare their energy and lattice constants from the output file to see how much effect this has on the true magnetic ground state for magnetic materials


```python
from ase.io import read,write
from ase.spacegroup import crystal
import os,numpy as np
from ase.optimize import BFGS
from ase.filters import FrechetCellFilter
from ase.calculators.espresso import EspressoProfile,Espresso
```

Lets consider Iron for example. Its one of most common mono elemental magnetic materials. Iron has aan atomic number of 26 [Ar]3d64S2 giving it 4 unpaired electrons. Unpaired electrons is a neccessary requirement for a system to exhibit magnetism but it is not enough on its own as many materials have unpaired electrons but are on their own not permanent magnet. For the purpose of this tutorial, we are dealing with unpaired electrons. 

### For this notebook, we can use the crystal function to build the bulk iron. We will need to look up the spacegroup number for iron, the basis (where the atomic coordinates will be derived), and the lattice constant. These information will be use to construct the bulk iron.

### We will be using the body centered cubic (bcc) phase of iron which has two atoms in its conventional unit cell and one atom in its primitive unit cell. Since we are modelling a typical ferromagnetic phase different than an antiferromagnetism, a one atom primitive cell suffices and will save calculation time.

>Notice that for the conventional unit cell of Fe, the lattice parameter we fed in is 2.8387. But when we request for the one atom primitive unti cell,the lattice parameters reduces to 2.4583. This is because to request for this one atom, the volume needs to be cut by about half. So instead of tracing from edge to edge in the bcc box, the primitive cell simply traces from edge to the center to match the reduced volume. That means sqrt((lattice/2)squared + (lattice/2)squared + (lattie/2)squared) = sqrt(3) / 2 x lattice.


```python
Bulk_Fe = crystal(symbols=["Fe"],basis = [0,0,0],cellpar=[2.8387,2.8387,2.8387,90,90,90],spacegroup=229,primitive_cell=True)

print(Bulk_Fe)

print(Bulk_Fe.cell.cellpar())
```

    Atoms(symbols='Fe', pbc=True, cell=[[-1.41935, 1.41935, 1.41935], [1.41935, -1.41935, 1.41935], [1.41935, 1.41935, -1.41935]], spacegroup_kinds=...)
    [  2.45838631   2.45838631   2.45838631 109.47122063 109.47122063
     109.47122063]
    


```python
Bulk_Fe.set_initial_magnetic_moments(4)
```


    ---------------------------------------------------------------------------

    TypeError                                 Traceback (most recent call last)

    Cell In[3], line 1
    ----> 1 Bulk_Fe.set_initial_magnetic_moments(4)
    

    File ~\AppData\Local\Python\pythoncore-3.15-64\Lib\site-packages\ase\atoms.py:618, in _LimitedAtoms.set_initial_magnetic_moments(self, magmoms)
        616 else:
        617     magmoms = np.asarray(magmoms)
    --> 618     self.set_array('initial_magmoms', magmoms, float,
        619                    magmoms.shape[1:])
    

    File ~\AppData\Local\Python\pythoncore-3.15-64\Lib\site-packages\ase\atoms.py:474, in _LimitedAtoms.set_array(self, name, a, dtype, shape)
        472 if b is None:
        473     if a is not None:
    --> 474         self.new_array(name, a, dtype, shape)
        475 else:
        476     if a is None:
    

    File ~\AppData\Local\Python\pythoncore-3.15-64\Lib\site-packages\ase\atoms.py:431, in _LimitedAtoms.new_array(self, name, a, dtype, shape)
        429 if dtype is not None:
        430     a = np.array(a, dtype, order='C')
    --> 431     if len(a) == 0 and shape is not None:
        432         a.shape = (-1,) + shape
        433 else:
    

    TypeError: len() of unsized object


The set_magnetic_moment method doesnt seem to accept as that error is a classic python error where when it expect a list, you feed in a single value. We will have to put the number in a bracket. If you have two iron atoms,you can set the same value as [4,4] or doffernet values as [4,3] depending on what you want.


```python
Bulk_Fe.set_initial_magnetic_moments([4])



```

The next is to optimize the bulk Fe to find the true ground state lattice parameters and the atomic positions


```python
profile = EspressoProfile(command = "C:/Users/Test_PC/Downloads/qe-7.5-win-oneapi-msmpi/bin/pw.exe",
                          pseudo_dir = r"C:\Users\Test_PC\Downloads\all_pbe_UPF_v1.5")
QE_flags = {"calculation":"scf",
            "prefix":"Bulk_Fe",
            "ecutwfc":60,
            "ecutrho":680,
            "conv_thr":1e-8,
            "input_dft":"pbe",
            "occupations":"smearing",
            "smearing":"gaussian",
            "degauss":0.01,
            "tprnfor":True,
            "tstress":True}

calculator = Espresso(profile=profile,
                      pseudopotentials={"Fe":"fe_pbe_v1.5.uspp.F.UPF"},
                      kpts = (6,6,6),
                      input_data = QE_flags,
                      directory = os.path.join(os.getcwd(),"Bulk_Fe"))

Bulk_Fe.calc = calculator

relaxer = BFGS(FrechetCellFilter(Bulk_Fe),trajectory="Bulk_Fe.traj")
relaxer.run(fmax=0.01)
```

          Step     Time          Energy          fmax
    BFGS:    0 06:07:58    -3406.190559        0.136549
    BFGS:    1 06:22:24    -3406.191037        0.045613
    BFGS:    2 06:30:44    -3406.191011        0.003196
    




    np.True_



Now that the calculation is finished. we can obtain the magnetic moment from the output file. Quantum espresso returns the `total magnetization` as Bohr Mag/cell. Since there is only one atom in the unit cell for our calculation, this is equal to bohr Mag/atom. If there are two atoms, we just divide the boh Mag/cell by 2 to get the bohr Mag/atom. 


```python
import glob

output_file = read(glob.glob(os.path.join(os.getcwd(),"Bulk_Fe","*.pwo*"))[0],index = -1, format="espresso-out")

print("-" *50)

print(f"The cell parameters are:")


print("cell parameter 'a':",output_file.cell.cellpar()[0])

print("cell parameter 'b':",output_file.cell.cellpar()[1])

print("cell parameter 'c':",output_file.cell.cellpar()[2])

print("-" * 50)

print(f"The total energy of the spin polarized calculation is:{output_file.get_potential_energy():.6f} eV")

print(f"The cell parameter 'a' has been relaxed from {Bulk_Fe.cell.cellpar()[0]} to {output_file.cell.cellpar()[0]}\n")
```

    --------------------------------------------------
    The cell parameters are:
    cell parameter 'a': 2.4511947829947798
    cell parameter 'b': 2.4511947829947798
    cell parameter 'c': 2.4511947829947798
    --------------------------------------------------
    The total energy of the spin polarized calculation is:-3406.191011 eV
    The cell parameter 'a' has been relaxed from 2.458386313722886 to 2.4511947829947798
    
    

2. *Now we can optimize the same Bulk_Fe but without setting the initial magnetic moment thereby treating it as a non spin polarized calculation*

We can print the resulting magnetic moments per atoms from the quantum espresso output file


```python
print(f"The magnetic moment per one Fe atom is", output_file.calc.get_magnetic_moments()[0]) #grabbing the first value because this returns a python lits

#The magnetic moments per one Fe atom is 2.275
```

    The magnetic moment per one Fe atom is 2.275
    


```python
os.makedirs(os.path.join(os.getcwd(),"Bulk_Fe_Non_spinpol"),exist_ok=True)

Bulk_Fe_non_spin = crystal(symbols=["Fe"],basis = [0,0,0],cellpar=[2.8387,2.8387,2.8387,90,90,90],spacegroup=229,primitive_cell=True)

profile = EspressoProfile(command = "C:/Users/Test_PC/Downloads/qe-7.5-win-oneapi-msmpi/bin/pw.exe",
                          pseudo_dir = r"C:\Users\Test_PC\Downloads\all_pbe_UPF_v1.5")
QE_flags = {"calculation":"scf",
            "prefix":"Bulk_Fe",
            "ecutwfc":60,
            "ecutrho":680,
            "conv_thr":1e-8,
            "input_dft":"pbe",
            "occupations":"smearing",
            "smearing":"gaussian",
            "degauss":0.01,
            "tprnfor":True,
            "tstress":True}

calculator = Espresso(profile=profile,
                      pseudopotentials={"Fe":"fe_pbe_v1.5.uspp.F.UPF"},
                      kpts = (6,6,6),
                      input_data = QE_flags,
                      directory = "Bulk_Fe_Non_spinpol")

Bulk_Fe_non_spin.calc = calculator

relaxer = BFGS(FrechetCellFilter(Bulk_Fe_non_spin),trajectory="Bulk_Fe_nonspin.traj")
relaxer.run(fmax=0.01)
```

          Step     Time          Energy          fmax
    BFGS:    0 07:50:32    -3405.547141        1.269520
    BFGS:    1 07:59:32    -3405.594788        0.458407
    BFGS:    2 08:07:50    -3405.600987        0.068859
    BFGS:    3 08:08:16    -3405.601107        0.001346
    




    np.True_




```python
import glob

output_file = read(glob.glob(os.path.join(os.getcwd(),"Bulk_Fe_Non_spinpol","*.pwo*"))[0],index = -1, format="espresso-out")

print("-" *50)

print(f"The cell parameters are:")


print("cell parameter 'a':",output_file.cell.cellpar()[0])

print("cell parameter 'b':",output_file.cell.cellpar()[1])

print("cell parameter 'c':",output_file.cell.cellpar()[2])

print("-" * 50)

print(f"The total energy of the spin NON polarized calculation is:{output_file.get_potential_energy():.6f} eV\n")

print(f"The cell parameter 'a' has been relaxed from {Bulk_Fe.cell.cellpar()[0]} to {output_file.cell.cellpar()[0]}\n")
```

    --------------------------------------------------
    The cell parameters are:
    cell parameter 'a': 2.392784229970656
    cell parameter 'b': 2.392784229970656
    cell parameter 'c': 2.392784229970656
    --------------------------------------------------
    The total energy of the spin NON polarized calculation is:-3405.601107 eV
    
    The cell parameter 'a' has been relaxed from 2.458386313722886 to 2.392784229970656
    
    

>It is obvious that the non spin polarized calculation under-represent the true ground state for bulk Fe as the lattice parameter of 2.39 is well below the experimental lattice constant of 2.482. And the total energy for the spin polarized calculation is lower than the non spin polarized calculation. The lower the DFT energy, the more stable the ground at 0K


```python

```
