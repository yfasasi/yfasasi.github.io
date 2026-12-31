---
title: "Effect of Slight atomic displacement on the Electronic Structure of Silicon"
excerpt: "Testing the Effect of atomic displacement on the bandgap of Silicon"
date: 2026-12-30
tags:
- ASE
- Pyprocar
---

In this notebook, we will apply slight atomic displacements to some number of silicon in the Silicon lattice to see how this affect the electronic band structure. Doping, symmetry breaking,strain or even application of pressure can change how a material behaves electronically. 


```python
import os,shutil,numpy as np
from pathlib import Path
from ase.io import read,write
from mp_api.client import MPRester
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from ase.spacegroup import crystal

(Path.cwd()/"Displacement_Si_calculations").mkdir(exist_ok=True)

Si_atoms = crystal(symbols="Si",basis = [0.125,.125,.125],cellpar=[5.4305]*3+[90]*3,spacegroup=227,primitive_cell=True,setting=2)

#print(Si_atoms.positions)

from spglib import get_symmetry_dataset

cell_tuple = (Si_atoms.cell,Si_atoms.get_scaled_positions(),Si_atoms.get_atomic_numbers())

spga = get_symmetry_dataset(cell_tuple)

#print(spga.international)
Si_idx = [atom.index for atom in Si_atoms if atom.symbol=="Si"]

Si_prim = Si_atoms.copy()

Si_prim[Si_idx[0]].position[0]+=0.05

#print(Si_prim.positions)

cell_tuples = (Si_prim.cell,Si_prim.get_scaled_positions(),Si_prim.get_atomic_numbers())

spgas = get_symmetry_dataset(cell_tuples)

#print(spgas.international)

lattice = Si_atoms.cell.bandpath(pbc=True)

bravais_lattice = Si_atoms.cell.get_bravais_lattice()


#print(lattice)

#print(bravais_lattice)
```

    /home/test_pc/miniconda3/envs/matsci/lib/python3.12/site-packages/tqdm/auto.py:21: TqdmWarning: IProgress not found. Please update jupyter and ipywidgets. See https://ipywidgets.readthedocs.io/en/stable/user_install.html
      from .autonotebook import tqdm as notebook_tqdm


    [[0.6788125 0.6788125 0.6788125]
     [4.7516875 4.7516875 4.7516875]]
    Fd-3m
    [[0.7288125 0.6788125 0.6788125]
     [4.7516875 4.7516875 4.7516875]]
    Imma
    BandPath(path='GXWKGLUWLK,UX', cell=[3x3], special_points={GKLUWX}, kpts=[37x3])
    FCC(a=5.4305)


# Symmetry succesfully dropped from Fd-3m to Imma. Cubic to a body centered orthorombic symmetry 

We can write the new Si_prim into an input file, carry out a vc-relax calculation and then run full band calculation. Then we will compare the band dispersion with what is obtainable from a cubic Si


```python
vc_relax_folder = Path.cwd()/"Displacement_Si_calculations"/"vc-relax"

vc_relax_folder.mkdir(parents=True,exist_ok=True)

input_qe_dict = {"calculation":"vc-relax","ecutwfc":60,"ecutrho":600,"etot_conv_thr":1e-6,"forc_conv_thr":2e-5,"conv_thr":1e-7,
                 "outdir":vc_relax_folder/"temp_vc_relax","prefix":"Si_vc_rlax","pseudo_dir":list((Path.cwd()).glob("*all_pbe*"))[0]}
pseudos = {"Si":"si_pbe_v1.uspp.F.UPF"}

write(vc_relax_folder/"Si_vc_relax.in",Si_prim,format="espresso-in",pseudopotentials =pseudos,kpts = (6,6,6),koffset=False,
      input_data = input_qe_dict)

with open(vc_relax_folder/"Si_vc_relax.in","r") as file_in,open(vc_relax_folder/"Si_vc_relax.out","w") as file_out:
    import subprocess,shutil
    subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=file_in,stdout=file_out,text=True,check=True,cwd=vc_relax_folder)
```




    'write(vc_relax_folder/"Si_vc_relax.in",Si_prim,format="espresso-in",pseudopotentials =pseudos,kpts = (6,6,6),koffset=False,\n      input_data = input_qe_dict)\n\nwith open(vc_relax_folder/"Si_vc_relax.in","r") as file_in,open(vc_relax_folder/"Si_vc_relax.out","w") as file_out:\n    import subprocess,shutil\n    subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=file_in,stdout=file_out,text=True,check=True,cwd=vc_relax_folder)'



## Part A: Bands Calculations


```python
#scf calculations
"""from copy import deepcopy

scf_input_dict = deepcopy(input_qe_dict)

Bulk_Si_opt = read(vc_relax_folder/"Si_vc_relax.out",format="espresso-out",index = -1)

bands_folder = Path.cwd()/"Displacement_Si_calculations"/"bands"

bands_folder.mkdir(parents=True,exist_ok=True)

scf_input_dict.update({"calculation":"scf","occupations":"smearing","smearing":"gaussian","degauss":0.05,
                       "outdir":bands_folder/"temp_Si_scf","prefix":"Si","nbnd":16})

#write(bands_folder/"scf.in",Bulk_Si_opt,format="espresso-in",kpts = (12,12,12),koffset=False,pseudopotentials=pseudos,
 #     input_data = scf_input_dict)

#with open(bands_folder/"scf.in","r") as file_input,open(bands_folder/"scf.out","w") as file_output:
 #   subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=file_input,stdout=file_output,text=True,check=True,cwd=bands_folder)

  #if "JOB DONE." in (bands_folder/"scf.out").read_text():
        #print("calculation done..proceeding to band calculation")

#bands calculation

lattice = Bulk_Si_opt.cell.bandpath(pbc=True)

bravais_lattice = Bulk_Si_opt.cell.get_bravais_lattice()

cell_tupless = (Bulk_Si_opt.cell,Bulk_Si_opt.get_scaled_positions(),Bulk_Si_opt.get_atomic_numbers())

spgass = get_symmetry_dataset(cell_tupless)

print(spgass.international)

print(lattice)

print(bravais_lattice)"""

    

```




    'from copy import deepcopy\n\nscf_input_dict = deepcopy(input_qe_dict)\n\nBulk_Si_opt = read(vc_relax_folder/"Si_vc_relax.out",format="espresso-out",index = -1)\n\nbands_folder = Path.cwd()/"Displacement_Si_calculations"/"bands"\n\nbands_folder.mkdir(parents=True,exist_ok=True)\n\nscf_input_dict.update({"calculation":"scf","occupations":"smearing","smearing":"gaussian","degauss":0.05,\n                       "outdir":bands_folder/"temp_Si_scf","prefix":"Si","nbnd":16})\n\n#write(bands_folder/"scf.in",Bulk_Si_opt,format="espresso-in",kpts = (12,12,12),koffset=False,pseudopotentials=pseudos,\n #     input_data = scf_input_dict)\n\n#with open(bands_folder/"scf.in","r") as file_input,open(bands_folder/"scf.out","w") as file_output:\n #   subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=file_input,stdout=file_output,text=True,check=True,cwd=bands_folder)\n\n  #if "JOB DONE." in (bands_folder/"scf.out").read_text():\n        #print("calculation done..proceeding to band calculation")\n\n#bands calculation\n\nlattice = Bulk_Si_opt.cell.bandpath(pbc=True)\n\nbravais_lattice = Bulk_Si_opt.cell.get_bravais_lattice()\n\ncell_tupless = (Bulk_Si_opt.cell,Bulk_Si_opt.get_scaled_positions(),Bulk_Si_opt.get_atomic_numbers())\n\nspgass = get_symmetry_dataset(cell_tupless)\n\nprint(spgass.international)\n\nprint(lattice)\n\nprint(bravais_lattice)'



### Something is wrong. The band path of the Si_atoms and the bandpath of the displaced Si atoms (Si_prim) is essentially the same FCC Bandpath. Meaning nothing changes. The displaced bandpath should correspond to orthorombic Imma bandpath not FCC.

One reason we can think is the the vc-relax snapped back the atoms during relaxation to the standard FCC symmetry. This should not be the case as our aim is to test the effect of atomic displacement on the band structure. 

The bravais lattice between the Si_prim (displaced coordinates) and the Si_atoms (the initial unperturbed Silicon) is the same. We want the bravais lattice of the unperturbed Si to be the true FCC and that of the perturbed Silicon to correspond to a displaced bravais lattice different than the Si_atoms.

It is possible that the order of operations should follow:
- vc-relax (ionic relaxation plus cell relaxation) the initial Si atoms without any perturbation at all.
- Obtain the vc-relaxed output, and then apply the perturbation (where we displaced the atomic coordinates)
- Then do scf,bands,and projwfc calculation to plot the band dispersion as shown in the ealier tutorial [band structure of FCC Silicon](https://yfasasi.github.io/portfolio/2026/12/electronic-band-structure-pdos-silicon/)


```python
#Since we already have the Si_atoms built, we can just use it

#and since we are starting all over again, we can create a new folder

base_folder = Path.cwd()/"Correct_Si_folder"

base_folder.mkdir(parents=True,exist_ok=True)

vc_relax_folder = base_folder/"vc_relax_folder"

vc_relax_folder.mkdir(parents=True,exist_ok=True)

input_qe_dict = {"calculation":"vc-relax","ecutwfc":60,"ecutrho":600,"etot_conv_thr":1e-6,"forc_conv_thr":2e-5,"conv_thr":1e-7,
                 "outdir":str(vc_relax_folder/"temp_vc_relax"),"prefix":"Si_vc_relax","pseudo_dir":list((Path.cwd()).glob("*all_pbe*"))[0]}
pseudos = {"Si":"si_pbe_v1.uspp.F.UPF"}

write(vc_relax_folder/"Si_vc_relax.in",Si_atoms,format="espresso-in",pseudopotentials =pseudos,kpts = (6,6,6),koffset=False,
      input_data = input_qe_dict)

"""with open(vc_relax_folder/"Si_vc_relax.in","r") as file_in,open(vc_relax_folder/"Si_vc_relax.out","w") as file_out:
    import subprocess,shutil
    subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=file_in,stdout=file_out,text=True,check=True,cwd=vc_relax_folder)"""

```


```python
#scf calculations
from copy import deepcopy

scf_input_dict = deepcopy(input_qe_dict)

Bulk_Si_opt = read(vc_relax_folder/"Si_vc_relax.out",format="espresso-out",index = -1)


from pymatgen.io.ase import AseAtomsAdaptor as a3

from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

copied_Si = Bulk_Si_opt.copy()

copied_Si.positions[0,0]+=0.05

spga = SpacegroupAnalyzer(a3.get_structure(copied_Si),symprec=1e-5)

#If we do not also break the cell degeneracy of the FCC bravais lattice, ASE wont know how to reconstruct the bravais lattice of the broken symmetry

#This is because ASE store the bandpath and the bravais lattice under the cell property

primitive_Si = a3.get_atoms(spga.get_primitive_standard_structure())

break_cell = primitive_Si.get_cell()

break_cell[:,0]*=1.001

primitive_Si.set_cell(break_cell,scale_atoms=True) #we scaled the atomic coordinates in proportion to the broken cell vector

bands_folder = Path.cwd()/"Correct_Si_folder"/"bands"

bands_folder.mkdir(parents=True,exist_ok=True)

scf_input_dict.update({"calculation":"scf","occupations":"smearing","smearing":"gaussian","degauss":0.05,
                       "outdir":str(bands_folder/"temp_Si_scf"),"verbosity":"high","prefix":"Si","nbnd":16})
#set verbosity = high in scf for band so we can use ASE to print the bandgap. verbosity=high will print enough eigenvalues for this

write(bands_folder/"scf.in",primitive_Si,format="espresso-in",kpts = (12,12,12),koffset=False,pseudopotentials=pseudos,
      input_data = scf_input_dict)

with open(bands_folder/"scf.in","r") as file_input,open(bands_folder/"scf.out","w") as file_output:
    subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=file_input,stdout=file_output,text=True,check=True,cwd=bands_folder)

  if "JOB DONE." in (bands_folder/"scf.out").read_text():
        print("calculation done..proceeding to band calculation")

#Band calculations

lattice = primitive_Si.cell.bandpath(pbc=True)

bands_input_dict = deepcopy(scf_input_dict)

bands_input_dict.update({"calculation":"bands","occupations":"smearing","smearing":"gaussian","degauss":0.05,
                       "outdir":bands_folder/"temp_Si_scf","prefix":"Si","nbnd":16,"nosym":True,"noinv":True})


from ase.dft.kpoints import parse_path_string

k_path_text_to_write = f"K_POINTS crystal_b\n12"

for points in parse_path_string(lattice.path.split(",")[0]):

    for point in points:
        coordinates = lattice.special_points[point]
        label = "\u0393" if "G" in point else point
        k_path_text_to_write+=f"\n{coordinates[0]:>7.4f} {coordinates[1]:>7.4f} {coordinates[2]:>7.4f} 30 ! {label}"
        
write(bands_folder/"bands.in",primitive_Si,format="espresso-in",pseudopotentials=pseudos,input_data = bands_input_dict)

if "K_POINTS gamma" in (bands_folder/'bands.in').read_text(encoding="utf-8"):
    content = (bands_folder/'bands.in').read_text(encoding="utf-8").replace("K_POINTS gamma",k_path_text_to_write)
    
(bands_folder/'bands.in').write_text(content,encoding="utf-8")

with open(bands_folder/"bands.in","r") as f_input,open(bands_folder/"bands.out","w") as f_output:
    subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=f_input,stdout=f_output,text=True,check=True,cwd=bands_folder)

if "JOB DONE." in (bands_folder/"bands.out").read_text():
    print("calculation done..proceeding to projwfc calculation")

#projwfc calculations: the Projwfc read updated wavefunctions files from the same directory as the bands.in (technically the scf temp dir)

(bands_folder/"kpdos.in").write_text(f"""&PROJWFC\n
outdir = '{bands_folder/"temp_Si_scf"}',
prefix = 'Si',
Emax = 13,
Emin = -13,
ngauss = 0,
degauss = 0.01,
DeltaE = 0.015,
filproj = 'Si',
filpdos = 'Si',
kresolveddos = .true.
/""")

with open(bands_folder/"kpdos.in","r") as fi_input,open(bands_folder/"kpdos.out","w") as fi_output:
    subprocess.run(["mpirun","-np","4",shutil.which("projwfc.x")],stdin=fi_input,stdout=fi_output,text=True,check=True,cwd=bands_folder)

        
```




    228




```python
#PDOS calculations

#part A:SCF has been done. we just copy into dos folder

DOS_DIR = Path.cwd()/"Correct_Si_folder"/"dos"

DOS_DIR.mkdir(parents=True,exist_ok=True)

temp_folder = list((DOS_DIR.parent/"bands").glob("*temp*"))[0]

shutil.copytree(temp_folder, DOS_DIR/temp_folder.name, dirs_exist_ok=True)

for file in ["scf.in","scf.out"]:shutil.copy(DOS_DIR.parent/"bands"/file,DOS_DIR)

#part B: NSCF calculation

nscf_input_dict = deepcopy(bands_input_dict)

nscf_input_dict.update({"calculation":"nscf","outdir":str(DOS_DIR/temp_folder.name),"prefix":"Si"})

write(DOS_DIR/"nscf.in",primitive_Si,format="espresso-in",kpts = (18,18,18),koffset=False,pseudopotentials=pseudos,
      input_data = nscf_input_dict)

with open(DOS_DIR/"nscf.in","r") as fil_input,open(DOS_DIR/"nscf.out","w") as fil_output:
    subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=fil_input,stdout=fil_output,text=True,check=True,cwd=DOS_DIR)

#Part C: projwfc for DOS
(DOS_DIR/"pdos.in").write_text(f"""&PROJWFC\n
outdir = '{DOS_DIR/temp_folder.name}',
prefix = 'Si',
Emax = 13,
Emin = -13,
ngauss = 0,
degauss = 0.01,
DeltaE = 0.015,
filproj = 'Si',
filpdos = 'Si',
kresolveddos = .false.
/""")

with open(DOS_DIR/"pdos.in","r") as f_input,open(DOS_DIR/"pdos.out","w") as f_output:
    subprocess.run(["mpirun","-np","4",shutil.which("projwfc.x")],stdin=f_input,stdout=f_output,text=True,check=True,cwd=DOS_DIR)

```


```python
from ase.dft.bandgap import bandgap

band_gap,vbm_details,cbm_details = bandgap(read(Path.cwd()/"Correct_Si_folder"/"bands"/"scf.out",format="espresso-out",index=-1).calc)

print(f"The PBE predicted bandgap for Silicon is {band_gap:.4f}")

print(f"Note that PBE DFT functional underestimate the fundamental bandgap for semiconductors")

"""We can confirm the printed infomation in another way."""

spin_valence,kpt_valence,band_valence = vbm_details

spin_conduction,kpt_conduction,band_conduction = cbm_details

#print(band_valence,band_conduction) #This is a quick check to see if the bandgap is indirect or direct. if both values are the same, its direct,else indirect

eigen_value_valence_band = read(Path.cwd()/"Correct_Si_folder"/"bands"/"scf.out",format="espresso-out",index=-1).calc.get_eigenvalues(
    spin = spin_valence,kpt=kpt_valence)[band_valence]

eigen_value_conduction_band = read(Path.cwd()/"Correct_Si_folder"/"bands"/"scf.out",format="espresso-out",index=-1).calc.get_eigenvalues(
    spin = spin_conduction,kpt=kpt_conduction)[band_conduction]

"""This will print al the eigen values """
print("-"*60)
Bangap = eigen_value_conduction_band - eigen_value_valence_band

print(f"The verified (predicted) PBE bandgap is:{Bangap}")

import numpy as np

print(np.allclose(band_gap,Bangap))


```

    The PBE predicted bandgap for Silicon is 0.3601
    Note that PBE DFT functional underestimate the fundamental bandgap for semiconductors
    ------------------------------------------------------------
    The verified (predicted) PBE bandgap is:0.3601000000000001
    True



```python
import matplotlib.pyplot as plt
import pyprocar

fig, (ax1, ax2) = plt.subplots(1, 2,figsize=(12, 6),dpi = 300,gridspec_kw={"width_ratios": [2.2, 1.0], "wspace": 0.45})

fermi_energy = 6.2541
energy_limits = [-13, 13]

pyprocar.bandsplot(code="qe",dirname=Path.cwd()/"Correct_Si_folder"/"bands",mode="parametric",orbitals=[1, 2, 3],cmap="coolwarm",
                   elimit=energy_limits,fermi=fermi_energy,ax=ax1,show=False)


pyprocar.dosplot(code="qe",dirname=Path.cwd()/"Correct_Si_folder"/"dos",mode="overlay_orbitals",orientation="vertical",atoms=[0, 1],
                 items={"Si": [0, [1, 2, 3]]},colors=["blue", "red", "green", "yellow"],elimit=energy_limits,fermi=fermi_energy,ax=ax2,
                 show=False)

if len(fig.axes) > 2:
    cbar_ax = fig.axes[-1]
    cbar_ax.set_ylabel("Orbital Character (0 = s, 1 = p)", fontsize=11, labelpad=10)
    cbar_ax.tick_params(labelsize=10)

ax1.set_title("Silicon Electronic Band Structure", fontsize=12, fontweight="bold", pad=10)


ax2.set_title("Projected DOS", fontsize=12, fontweight="bold", pad=10)
ax2.set_xlabel("PDOS (states/eV)", fontsize=11)
ax2.set_ylabel("")
ax2.tick_params(labelleft=False)
ax2.legend(["Si 3s", "Si 3p"], loc="upper right", frameon=True, fontsize=10)

plt.savefig(Path.cwd()/"Correct_Si_folder"/"si_bands_pdos_beautiful.png", dpi=300, bbox_inches="tight")
print("Saved si_bands_pdos_beautiful.png!")

```

    If you want more detailed logs, set verbose to 2 or more
    ____________________________________________________________________________________________________
     ____        ____
    |  _ \ _   _|  _ \ _ __ ___   ___ __ _ _ __ 
    | |_) | | | | |_) | '__/ _ \ / __/ _` | '__|
    |  __/| |_| |  __/| | | (_) | (_| (_| | |   
    |_|    \__, |_|   |_|  \___/ \___\__,_|_|
           |___/
    A Python library for electronic structure pre/post-processing.
    
    Version 6.5.0 created on Mar 6th, 2025
    
    Please cite:
    - Uthpala Herath, Pedram Tavadze, Xu He, Eric Bousquet, Sobhit Singh, Francisco Muñoz and Aldo Romero.,
      PyProcar: A Python library for electronic structure pre/post-processing.,
      Computer Physics Communications 251, 107080 (2020).
    
    - L. Lang, P. Tavadze, A. Tellez, E. Bousquet, H. Xu, F. Muñoz, N. Vasquez, U. Herath, and A. H. Romero,
      Expanding PyProcar for new features, maintainability, and reliability.,
      Computer Physics Communications 297, 109063 (2024).
    
    Developers:
    - Francisco Muñoz
    - Aldo Romero
    - Sobhit Singh
    - Uthpala Herath
    - Pedram Tavadze
    - Eric Bousquet
    - Xu He
    - Reese Boucher
    - Logan Lang
    - Freddy Farah
        
    ____________________________________________________________________________________________________
    
                There are additional plot options that are defined in the configuration file. 
                You can change these configurations by passing the keyword argument to the function.
                To print a list of all plot options set `print_plot_opts=True`
    
                Here is a list modes : plain , parametric , scatter , atomic , overlay , overlay_species , overlay_orbitals
                
    ____________________________________________________________________________________________________
    Plotting bands in parametric mode
    If you want more detailed logs, set verbose to 2 or more
    ____________________________________________________________________________________________________
     ____        ____
    |  _ \ _   _|  _ \ _ __ ___   ___ __ _ _ __ 
    | |_) | | | | |_) | '__/ _ \ / __/ _` | '__|
    |  __/| |_| |  __/| | | (_) | (_| (_| | |   
    |_|    \__, |_|   |_|  \___/ \___\__,_|_|
           |___/
    A Python library for electronic structure pre/post-processing.
    
    Version 6.5.0 created on Mar 6th, 2025
    
    Please cite:
    - Uthpala Herath, Pedram Tavadze, Xu He, Eric Bousquet, Sobhit Singh, Francisco Muñoz and Aldo Romero.,
      PyProcar: A Python library for electronic structure pre/post-processing.,
      Computer Physics Communications 251, 107080 (2020).
    
    - L. Lang, P. Tavadze, A. Tellez, E. Bousquet, H. Xu, F. Muñoz, N. Vasquez, U. Herath, and A. H. Romero,
      Expanding PyProcar for new features, maintainability, and reliability.,
      Computer Physics Communications 297, 109063 (2024).
    
    Developers:
    - Francisco Muñoz
    - Aldo Romero
    - Sobhit Singh
    - Uthpala Herath
    - Pedram Tavadze
    - Eric Bousquet
    - Xu He
    - Reese Boucher
    - Logan Lang
    - Freddy Farah
        
    ____________________________________________________________________________________________________
    
                There are additional plot options that are defined in a configuration file. 
                You can change these configurations by passing the keyword argument to the function
                To print a list of plot options set print_plot_opts=True
    
                Here is a list modes : plain , parametric , parameteric_line , stack , stack_orbitals , stack_species , overlay , overlay_orbitals , overlay_species
    ____________________________________________________________________________________________________
    Plotting DOS in overlay orbitals mode
    The plot only considers atoms ['Si' 'Si']
    Setting xlabel and ylabel for vertical orientation
    Saved si_bands_pdos_beautiful.png!



    
![Band and PDOS image of displaced Si](/images/si_bands_pdos_beautiful.png)
    


# Conclusion: Despite breaking cubic symmetry, Silicon remains an indirect-band-gap semiconductor. 

The PBE bandgap reduces from 0.61 eV in pristine Silicon to 0.36 eV in this displaced Silicon.
