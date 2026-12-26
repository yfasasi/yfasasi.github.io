---
title: 'Electronic Band Structure and Projected Density of States: Part 1'
excerpt: 'How to carry out a Full Band Structure Calculation using ASE,Pymatgen, Quantum Espresso and Pyprocar within Jupyter Notebook'
date: 2026-12-26
permalink: /portfolio/2026/12/electronic-band-structure-pdos-silicon/
tags:
  - Pyprocar
  - ASE
  - Quantum Espresso
  - Pymatgen
---

(1) **Introduction: Band dispersion and Pyprocar installation**

This will be the first in a series of notebooks exploring electronic band structure. A band structure plot, sometimes referred to as a band dispersion plot, shows the allowed energies of electrons ($E$) as a function of their wavevectors ($\mathbf{k}$) along high-symmetry paths in the first Brillouin zone. The band dispersion plot can allow access to a series of information such as the nature of the material in question : whether it is semiconducting,mettalic or insulator depending on the nature of the valence band (where electrons naturally resides) and conduction band (where electrons mostly go to upon leaving the valence band for any reason at all). The shape of the band can tell us how fast the electrons move within the crystal. It is common to interprete very flat band along a specific momentum space as electrons having low mobility. Infomation about electrical conductivity can also be accessed, albeit with more calculations. 

Although people compare the `VB` and `CB` to be `HOMO` and `LUMO`, they are actually distinct concepts, but could be understood from that lens. The HOMO (Highest occupied molecular orbital) and the LUMO (lowest unoccupied molecular orbitals) are terminologies used for molecules and they describe discrete energy level in an isolated molecule. For crystals, such as semiconductors (at leats most of them except the armophous ones), valence band and conduction band describes the area of highest occupied orbital and area of lowest unoccupied orbital best and describe continous energy bands formed by overlapping atomic orbitals across periodic crystals.

In Density Functional Theory (DFT), there are various codes available to plot the band disperison and the accompanied density of states that shows the atomic or orbital contributions to the band dispersion allowing us to see which orbital contributes where in the band plot. One I especially love to use is [Pyprocar](https://pyprocar.readthedocs.io/en/stable/). Pyprocar is especially handy because it can be incorporated easily in a jupyter notebook workflow. It also allows easy access to fat bands allowing us to see the weight of each atomic orbital in the band dispersion. All with very few lines of codes. 


(2.) **Silicon workflow and directory setup** 

This first notebook will explore the band structure and projected density of states (PDOS) of a very common semiconductor material (Silicon). We are going to use Pyprocar. Pyprocar can be installed using `pip install pyprocar` in a jupyter notebook cell. If you expeerience any issue, add an exclamation marak before the pip (`!pip install pyprocar`). 

For a succesfull calculations, and unlike other codes or plotting GUIs, Pyprocar requires only two separate directories: `bands` and `dos` directories. The band directory contains input and output files for the bands plot, and the dos directory contains input and output files for projected density of states. Both directories have a common input and output file and that is the scf file (`scf.in` and `scf.out`). The scf.out file yield the converged charge density by solving the kohn sham equation and you need this for all subsequent calculations. 

In the bands directory, you want to have the following input files : (1) scf.in (2) bands.in and (3) kpdos.in. They should be named this way because pyprocar parser can be sometimes strict. 

In the dos directory/folder, you want to have the following files: (1) scf.in - or you can simply simply just copy and paste the scf.in file from the bands folder (2) nscf.in (3) pdos.in. 

As it is custom with DFT calculation where you would need to reuse the charge density from the scf calculation, you usually want to ensure that the `prefix` and `outdir` flag matches across input files. This is to ensure that subsequent calculations can easily locate the charge density file from the scf temp directory. The `charge density` file is usually saved inside a `.save` subfolder in the `temp` folder.

We wil go over all of these in a bit to have an idea of how to structure and create all these input and output files and folders.

> For convenience, you can create a general folder for Silicon calculations. In my workflow, I have named this folder as `Si_calculations`. Inside this folder, create the two subfolders mentioned above : `bands` and `dos` where the respective input and output files will be created. The `pathlib` module in python is very handy for this as it allow cross-platform adaptation of scripts.
> For convenience we are also going to be importing the Silicon from the materials project. and then standardizing it for our own use. This [tutorial](https://yfasasi.github.io/portfolio/materials_project/) could be very useful and it shows how to install mp_api and import crystal structure from the materials project
> Also in previous tutorials, we went through how to download Quantum Espresso package to your local PC, But that version of Quantum Espresso was Version 7.5 which I just found out while running this script earlier doesnt work well with Pyprocar for some reasons. You might need to get Quantum Espresso version 6.8 which is what we are going to use in this tutorial. 

> **Installing Quantum ESPRESSO v6.8 (WSL + Conda):** In previous tutorials, we installed Quantum ESPRESSO v7.5, which for now has some compatibility issues with PyProcar's XML/projection parser. To make sure everything is good, we will use **Quantum ESPRESSO v6.8** in this notebook. If you are on Windows, open your **WSL (Ubuntu)** terminal and install v6.8 into a dedicated Conda environment using `conda-forge`:
> ```bash
> # 1. Create and activate a Conda environment from your terminal
> conda create -n DFT_Projects python=3.10 -y
> conda activate DFT_Projects
>
> # 2. Install Quantum ESPRESSO v6.8 from conda-forge
> conda install -c conda-forge qe=6.8 -y
>
> # 3. Install PyProcar, Pymatgen, ASE, and Jupyter inside the same environment
> pip install pyprocar pymatgen ase mp-api jupyterlab
> ```
> Once installed, verify your version by running `pw.x --version` (it should say `Program PWSCF v.6.8`) and launch JupyterLab from that environment.
> To launch a jupyternotebbok from the same enviroment, just type Jupyer lab, and you can copy one of the given links to a browser, and it will drop you straight into a folder named "DFT_Projects" that you already create with conda



```python
from pathlib import Path
from mp_api.client import MPRester
from pymatgen.io.ase import AseAtomsAdaptor as converter
import os,numpy as np

with MPRester() as mpr:
    structure = mpr.get_structure_by_material_id("mp-149") #mp-149 is the mpid for Si on materials projects
    print(structure)

"""after printing the imported structure, it contains some very tiny numerical noise due to DFT relaxation. Material project relaxed their structure
and it could be good to snap these back to their standard values especially the reported angles"""

from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

atoms = SpacegroupAnalyzer(structure,symprec=0.001).get_refined_structure()

#print(atoms) uncomment to print

print("-"*50)

"""leaving this here regardless but this returns the 8 atoms conventional cell. while it also snaps the wyckoffs and lattice parameters
back to their exact symmetry, it returns the 8 atom conventional cell which is too large for the type of calculation we want in this notebook"""

atoms = SpacegroupAnalyzer(structure).get_primitive_standard_structure() #this returns the primitive cell and snaps the symmetry back to ideal

#print(atoms) uncomment, and then remove this comment to print

Bulk_Si = converter.get_atoms(atoms) #This convert imported pymatgen atoms object to ASE object so we can easily attach a calculator

print(Bulk_Si)

```

    Retrieving MaterialsDoc documents: 100%|███████████████████████████████████████████████| 1/1 [00:00<00:00, 8081.51it/s]

    Full Formula (Si2)
    Reduced Formula: Si
    abc   :   3.849278   3.849279   3.849278
    angles:  60.000012  60.000003  60.000011
    pbc   :       True       True       True
    Sites (2)
      #  SP        a      b      c
    ---  ----  -----  -----  -----
      0  Si    0.875  0.875  0.875
      1  Si    0.125  0.125  0.125
    --------------------------------------------------
    MSONAtoms(symbols='Si2', pbc=True, cell=[[4.377070542011193e-16, 2.7218511864697263, 2.7218511864697263], [2.7218511864697263, 0.0, 2.7218511864697263], [2.721851186469727, 2.7218511864697263, 3.333306343265576e-16]])


    


## Now we can create folders and write the atoms object into a file for calculations. For this, we are not going to use an ASE calculator, we are going to use the python subprocess to run all calculations within these cells.


```python
(Path.cwd()/"Si_calculations").mkdir(exist_ok=True) #

"""This creates the Si_calculations folder. I have wrapped the Path object in a bracket because I got errors if I didnt. It seems without the bracket
the mkdir is trying to create a directory with the "Si_calculations" string due to the "." operator having higher precedence than the /"""

#This can be avoided by using this 

#os.makedirs(Path(os.getcwd())/"Si_calculations",exist_ok=True) 

#You need to wrap the top level os.getcwd() which get your current working directory in a Path(). This way you can use "/" which makes the path OS agnostic

"""Now we can create the bands and dos subfolders inside the Si_calculations folder"""

for sub_folder in ["bands","dos"]:(Path.cwd()/"Si_calculations"/sub_folder).mkdir(exist_ok=True)

```

### It is okay to carry out a variable cell relaxation of the atoms object (we are using the Quantum Espresso code here). Although, this has been done by the materials project, but sometimes the functionals and the various input settings used might be different than what you want to use. It doesnt hurt to do this again to get the optimized atoms objects for subsequent calculations


```python
import shutil,subprocess
from ase.io import write
vc_relax_input_dict = {"calculation":"vc-relax","input_dft":"pbe","etot_conv_thr":1e-6,"forc_conv_thr":2e-5,"ecutwfc":60,"ecutrho":600,
                       "conv_thr":1e-7,"press":0.5,"occupations":"smearing","smearing":"gaussian","degauss":0.01,
                      "outdir":Path.cwd()/"Si_calculations"/"bands"/"temp","prefix":"Si","pseudo_dir":Path.cwd()/"all_pbe_UPF_v1.5"}

write(Path.cwd()/"Si_calculations"/"bands"/"vc_relax.in",Bulk_Si,format="espresso-in",crystal_coordinates=True,input_data = vc_relax_input_dict,
      pseudopotentials = {"Si":"si_pbe_v1.uspp.F.UPF"},kpts = (6,6,6),koffset=False)

with open(Path.cwd()/"Si_calculations"/"bands"/"vc_relax.in","r") as f_input,open(Path.cwd()/"Si_calculations"/"bands"/"vc_relax.out","w") as f_output:

    subprocess.run([shutil.which("pw.x")],stdin=f_input,stdout=f_output,check=True,text=True,cwd=Path.cwd()/"Si_calculations"/"bands")

    """shuti.which([executable],path="") is very useful to quickly find the path to the program you want to run if its already downloaded on your PC"""

if "JOB DONE." in (Path.cwd()/"Si_calculations"/"bands"/"vc_relax.out").read_text():print("vc-relax is done..proceed")
```

    [DESKTOP-PT7N1IK:27632] mca_base_component_repository_open: unable to open mca_btl_openib: librdmacm.so.1: cannot open shared object file: No such file or directory (ignored)


    vc-relax is done..proceed


    Note: The following floating-point exceptions are signalling: IEEE_UNDERFLOW_FLAG IEEE_DENORMAL


## Now we extract the final optimized atoms object from the vc_relax.out file. and proceed to write an scf file to converge the charge density. 

Because pyprocar expect to parse the fermi energy from the scf.out file, we need to apply a little smearing to the system even tho Silicon isnt a metal. It is ok. we will also add the `nbnd` keyword and make sure its enough to cover the conduction bands too. Si has 4 valence electrons and there are 2 atoms of Si in the unit cell, that makes 8 electrons..we can just add probbaly 4 to 6 more electrons to appropriately cater for the condcution bands too. If we use occupations=fixed, QE will only print the highest occupied and lowest occupied from which the bandgap can sometimes be approximated. However, using a little smearing has some advantages: (1) it allows the ASE bandgap module to extrcat the bandgap easily if we want, and (2) it lets pyprocar parse the fermi energy directly from the scf.out file

We will change the calculation flag to `scf` for scf calculations


```python
from copy import deepcopy # to copy the dictionary properly

scf_input_dict = deepcopy(vc_relax_input_dict)

scf_input_dict.update({"calculation":"scf","nbnd":12,
                      "tprnfor":True,"tstress":True}) #updating the file to print force and stress. You may not have to

from ase.io import read

relaxed_output = read(Path.cwd()/"Si_calculations"/"bands"/"vc_relax.out",format="espresso-out",index=-1)

write(Path.cwd()/"Si_calculations"/"bands"/"scf.in",relaxed_output,format="espresso-in",crystal_coordinates=True,input_data = scf_input_dict,
      pseudopotentials = {"Si":"si_pbe_v1.uspp.F.UPF"},kpts = (12,12,12),koffset=False)

with open(Path.cwd()/"Si_calculations"/"bands"/"scf.in","r") as file_input,open(Path.cwd()/"Si_calculations"/"bands"/"scf.out","w") as file_output:

    subprocess.run([shutil.which("pw.x")],stdin=file_input,stdout=file_output,check=True,text=True,cwd=Path.cwd()/"Si_calculations"/"bands")

if "JOB DONE." in (Path.cwd()/"Si_calculations"/"bands"/"scf.out").read_text():print("scf is done..proceed")

```

    [DESKTOP-PT7N1IK:27795] mca_base_component_repository_open: unable to open mca_btl_openib: librdmacm.so.1: cannot open shared object file: No such file or directory (ignored)


    scf is done..proceed


    Note: The following floating-point exceptions are signalling: IEEE_UNDERFLOW_FLAG IEEE_DENORMAL


Since we use a quite dense kpts for scf calculation, it is sometimes enough to extract the bandgap from the scf.out. If you use smearing in the input file, and you use enough nbnd, you can use the `ASE bandgap` module to do this. The ASE bandgap function returns the electronic details as a tuple (bandgap,vbm,cbm). The vbm returned is comprised of `(spin,kpts and band index)` particular to the valence band maxima. Same for the returned cbm


```python
from ase.dft.bandgap import bandgap

band_gap,vbm_details,cbm_details = bandgap(read(Path.cwd()/"Si_calculations"/"bands"/"scf.out",format="espresso-out",index=-1).calc)

print(f"The PBE predicted bandgap for Silicon is {band_gap:.4f}")

print(f"Note that PBE DFT functional underestimate the fundamental bandgap for semiconductors")

"""We can confirm the printed infomation in another way."""

spin_valence,kpt_valence,band_valence = vbm_details

spin_conduction,kpt_conduction,band_conduction = cbm_details

#print(band_valence,band_conduction) #This is a quick check to see if the bandgap is indirect or direct. if both values are the same, its direct,else indirect

eigen_value_valence_band = read(Path.cwd()/"Si_calculations"/"bands"/"scf.out",format="espresso-out",index=-1).calc.get_eigenvalues(
    spin = spin_valence,kpt=kpt_valence)[band_valence]

eigen_value_conduction_band = read(Path.cwd()/"Si_calculations"/"bands"/"scf.out",format="espresso-out",index=-1).calc.get_eigenvalues(
    spin = spin_conduction,kpt=kpt_conduction)[band_conduction]

"""This will print al the eigen values """
print("-"*60)
Bangap = eigen_value_conduction_band - eigen_value_valence_band

print(f"The verified (predicted) PBE bandgap is:{Bangap}")

import numpy as np

print(np.allclose(band_gap,Bangap))

```

    The PBE predicted bandgap for Silicon is 0.6137
    Note that PBE DFT functional underestimate the fundamental bandgap for semiconductors
    ------------------------------------------------------------
    The verified (predicted) PBE bandgap is:0.6136999999999997
    True


**The 2nd file needed to plot the band dispersion (without the PDOS yet) is the bands.in and bands.out file. We cam write the file and submit the calculation**

We need to derive the bandpath along high symmetry path in the brillouin zone. and then write the path in a crystal_b format. This time different that K_POINTS GAMMA used for scf calculations. We can use ASE to do all of these.

The bandpath is a cell property. We can think of it this way. It can then be derived having known the cell vectors


```python
bands_path = read(Path.cwd()/"Si_calculations"/"bands"/"scf.out",format="espresso-out",index=-1).cell.bandpath(pbc=True)

"""passing pbc = true return bandpath for  a3D bulk system. we dont have to. but sometimes if we need a 2d path for a 2D material, we just pass pbc = [True,True,False]"""
print(bands_path)

"""This returns a setyawan-curtarolo hard coded path for the crystal system of Silicon. This works generally. But for a more robust and stable format,
the Latimer Munro, Kristin persson new path system might be invoked with pymatgen"""
```

    BandPath(path='GXWKGLUWLK,UX', cell=[3x3], special_points={GKLUWX}, kpts=[37x3])





    'This returns a setyawan-curtarolo hard coded path for the crystal system of Silicon. This works generally. But for a more robust and stable format,\nthe Latimer Munro, Kristin persson new path system might be invoked with pymatgen'



This returns a setyawan-curtarolo hard coded path for the crystal system of Silicon. This works generally. But for a more robust and stable format,
the Latimer Munro, Kristin persson new path system might be invoked with pymatgen. The latimer munro maximally inclusive bandpath returns a dynamic path from the reciprocal space of the specific material in question. You can read their paper here [latimer+Kristin paper](https://perssongroup.lbl.gov/papers/munro_improved_symmetry_based_2020.pdf)

The returned setyawan curtarolo bandpath here contain path discontinuity. It is okay if we remove the path after the ","


```python
kpath_text_to_write = f"K_POINTS crystal_b\n{len(bands_path.path.split(",")[0])}"
for point in bands_path.path.split(",")[0]:
    coordinates = bands_path.special_points[point]
    label = "\u0393" if "G" in point else point
    kpath_text_to_write+=f"\n{coordinates[0]:.4f} {coordinates[1]:.4f} {coordinates[2]:.4f} 30 ! {label}"

bands_dict = deepcopy(scf_input_dict)

bands_dict.update({"calculation":"bands","nosym":True,"noinv":True})

write(Path.cwd()/"Si_calculations"/"bands"/"bands.in",relaxed_output,format="espresso-in",crystal_coordinates=True,input_data = bands_dict,
      pseudopotentials = {"Si":"si_pbe_v1.uspp.F.UPF"})

with open(Path.cwd()/"Si_calculations"/"bands"/"bands.in","r") as f:
    content = f.read()
if "K_POINTS gamma" in content:
    new_content = content.replace("K_POINTS gamma",kpath_text_to_write)

with open(Path.cwd()/"Si_calculations"/"bands"/"bands.in","w") as f:
    f.write(new_content)
with open(Path.cwd()/"Si_calculations"/"bands"/"bands.in","r") as files_in,open(Path.cwd()/"Si_calculations"/"bands"/"bands.out","w") as files_out:

    subprocess.run([shutil.which("pw.x")],stdin=files_in,stdout=files_out,check=True,text=True,cwd=Path.cwd()/"Si_calculations"/"bands")

if "JOB DONE." in (Path.cwd()/"Si_calculations"/"bands"/"bands.out").read_text():print("bands is done..proceed")

```

    [DESKTOP-PT7N1IK:27941] mca_base_component_repository_open: unable to open mca_btl_openib: librdmacm.so.1: cannot open shared object file: No such file or directory (ignored)


    bands is done..proceed


    Note: The following floating-point exceptions are signalling: IEEE_UNDERFLOW_FLAG IEEE_DENORMAL



```python
kpdos_to_write = f"""&PROJWFC
prefix = 'Si',
outdir = '{Path.cwd()/"Si_calculations"/"bands"/"temp"}',
Emax = 13,
Emin = -13,
ngauss = 0,
degauss = 0.01,
DeltaE = 0.015,
filpdos = 'Si',
filproj = 'Si',
kresolveddos = .true.,
/
"""

(Path.cwd()/"Si_calculations"/"bands"/"kpdos.in").write_text(kpdos_to_write,encoding = "utf-8")

with open(Path.cwd()/"Si_calculations"/"bands"/"kpdos.in","r") as in_file,open(Path.cwd()/"Si_calculations"/"bands"/"kpdos.out","w") as out_file:

    subprocess.run([shutil.which("projwfc.x")],stdin=in_file,stdout=out_file,check=True,text=True,cwd=Path.cwd()/"Si_calculations"/"bands")

if "JOB DONE." in (Path.cwd()/"Si_calculations"/"bands"/"kpdos.out").read_text():print("kpds is done..proceed to plot with pyprocar")

```

    [DESKTOP-PT7N1IK:28474] mca_base_component_repository_open: unable to open mca_btl_openib: librdmacm.so.1: cannot open shared object file: No such file or directory (ignored)


    kpds is done..proceed to plot with pyprocar


    Note: The following floating-point exceptions are signalling: IEEE_UNDERFLOW_FLAG IEEE_DENORMAL


# DOS

To plot the PDOS alongside the band dispersion, we need to run the nscf calculation.

We also need the scf.in and scf.out. But since we already have these inside the bands folder, we just need to copy them into the dos folder


```python
#scf calculation for dos

scf_input_dict = deepcopy(vc_relax_input_dict)

scf_input_dict.update({"calculation":"scf","nbnd":12,
                      "tprnfor":True,"tstress":True,
                      "outdir":Path.cwd()/"Si_calculations"/"dos"/"temp"}) #updating the file to print force and stress. You may not have to

from ase.io import read

relaxed_output = read(Path.cwd()/"Si_calculations"/"bands"/"vc_relax.out",format="espresso-out",index=-1)

write(Path.cwd()/"Si_calculations"/"dos"/"scf.in",relaxed_output,format="espresso-in",crystal_coordinates=True,input_data = scf_input_dict,
      pseudopotentials = {"Si":"si_pbe_v1.uspp.F.UPF"},kpts = (12,12,12),koffset=False)

with open(Path.cwd()/"Si_calculations"/"dos"/"scf.in","r") as file_input,open(Path.cwd()/"Si_calculations"/"dos"/"scf.out","w") as file_output:

    subprocess.run([shutil.which("pw.x")],stdin=file_input,stdout=file_output,check=True,text=True,cwd=Path.cwd()/"Si_calculations"/"dos")

if "JOB DONE." in (Path.cwd()/"Si_calculations"/"dos"/"scf.out").read_text():print("scf is done..proceed")
```

    [DESKTOP-PT7N1IK:28524] mca_base_component_repository_open: unable to open mca_btl_openib: librdmacm.so.1: cannot open shared object file: No such file or directory (ignored)


    scf is done..proceed


    Note: The following floating-point exceptions are signalling: IEEE_UNDERFLOW_FLAG IEEE_DENORMAL



```python
"""for file in ["scf.in","scf.out"]:shutil.copy(Path.cwd()/"Si_calculations"/"bands"/file,
                                             Path.cwd()/"Si_calculations"/"dos")"""
#nscf calculations

nscf_input_dict = deepcopy(scf_input_dict)

nscf_input_dict.update({"calculation":"nscf"})

write(Path.cwd()/"Si_calculations"/"dos"/"nscf.in",relaxed_output,format="espresso-in",crystal_coordinates=True,input_data = nscf_input_dict,
      pseudopotentials = {"Si":"si_pbe_v1.uspp.F.UPF"},kpts = (18,18,18),koffset=False)

with open(Path.cwd()/"Si_calculations"/"dos"/"nscf.in","r") as file_input,open(Path.cwd()/"Si_calculations"/"dos"/"nscf.out","w") as file_output:

    subprocess.run([shutil.which("pw.x")],stdin=file_input,stdout=file_output,check=True,text=True,cwd=Path.cwd()/"Si_calculations"/"dos")

if "JOB DONE." in (Path.cwd()/"Si_calculations"/"dos"/"nscf.out").read_text():print("nscf is done..proceed")
```

    [DESKTOP-PT7N1IK:28711] mca_base_component_repository_open: unable to open mca_btl_openib: librdmacm.so.1: cannot open shared object file: No such file or directory (ignored)


    nscf is done..proceed


    Note: The following floating-point exceptions are signalling: IEEE_UNDERFLOW_FLAG IEEE_DENORMAL



```python
pdos_to_write = f"""&PROJWFC
prefix = 'Si',
outdir = '{Path.cwd()/"Si_calculations"/"dos"/"temp"}',
Emax = 13,
Emin = -13,
ngauss = 0,
degauss = 0.01,
DeltaE = 0.015,
filpdos = 'Si',
filproj = 'Si',
kresolveddos = .false.,
/
"""

(Path.cwd()/"Si_calculations"/"dos"/"pdos.in").write_text(pdos_to_write,encoding = "utf-8")

with open(Path.cwd()/"Si_calculations"/"dos"/"pdos.in","r") as in_file,open(Path.cwd()/"Si_calculations"/"dos"/"pdos.out","w") as out_file:

    subprocess.run([shutil.which("projwfc.x")],stdin=in_file,stdout=out_file,check=True,text=True,cwd=Path.cwd()/"Si_calculations"/"dos")

if "JOB DONE." in (Path.cwd()/"Si_calculations"/"dos"/"pdos.out").read_text():print("pdos is done..proceed to plot with pyprocar")

```

    [DESKTOP-PT7N1IK:29167] mca_base_component_repository_open: unable to open mca_btl_openib: librdmacm.so.1: cannot open shared object file: No such file or directory (ignored)


    pdos is done..proceed to plot with pyprocar


    Note: The following floating-point exceptions are signalling: IEEE_UNDERFLOW_FLAG IEEE_DENORMAL



```python
from pathlib import Path
from matplotlib import pyplot as plt
import pyprocar

fig, (ax1, ax2) = plt.subplots(1, 2,figsize=(8, 5),sharey=True,gridspec_kw={"width_ratios":(5,4), "wspace": 0.5})

pyprocar.bandsplot(code="qe",dirname = str(Path.cwd() / "Si_calculations" / "bands"),mode="parametric", atoms=[0,1],orbitals =[1,2,3],
                   elim=[-50, 20],ax=ax1,show=False)

pyprocar.dosplot(code="qe",dirname=str(Path.cwd() / "Si_calculations" / "dos"),mode="overlay_orbitals", atoms = [0,1],
                 orbitals = [0,1,2,3],
                 orientation="vertical", elim=[-50, 20],
                 ax=ax2,show=False)

ax2.set_ylabel("")
plt.tight_layout()
plt.show()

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


    /tmp/ipykernel_6272/2572268304.py:16: UserWarning: This figure includes Axes that are not compatible with tight_layout, so results might be incorrect.
      plt.tight_layout()



    
![Electronic_band structure of Silicon](/images/Electronic_band_structure_pdos_Silicon_21_2.png)
    


Explanation of the plots

- The width between the band dispersion and the DOS has been adjusted to give the band's color bar enough room. The color bar goes from deep blue to deep red. Since we only plot the two Silicon atoms (indicated by atoms = [0,1]), and P (the three P orbitals, px py and pz) orbitals,the deep blue region correspond to area with very little contributions from the orbitals we are plotting (since the weight is very low there) and the deep red (weight ~ 0.8 to ~1.0) correpond to regions with very high contribution from the orbital we are plotting. This is the parametric mode that allows one to make sense of the plotted fat band.
- The region below the fermi level (0.0) is the valence band (VB) and the region above is the conduction band (CB). At the the top of the valence band, the most contribution is coming essentially from the P orbital (No other orbital such as S orbital), and the very bottom of the VB is the deep blue color which are not representative of the P orbital that we are plotting. That is most likely the deep core S orbital states. At the bottom of the CB, the color goes from light blue to yellow to a little bit red, this is hybrization coming from a mixture of more than one orbital (likely P and S orbital).
- The PDOS is there to support the band structure and offer more explanation.
- In other series, we can see go deeper into what we can do with these details.

# Here are a couple errors I hit when running this calculation:

- The pw.x bands calculation gave error about kpoint not matching between the scf and bands calculation. This is because the symmetry was left turned oON with ibrav = 0. This is how ASE format its input file. We added two flags : `nosym=.true.` and `noinv=.true.` to turn off crystal symmetry in bands.in so that Quantum Espresso can compute eigenvalues on the list of k-points along the path we specified in the input file.
- pyprocar wants to plot the DOS energy on the horizontal axis. But since we want to lay the band dispersion and the DOS side by side and want the energy on DOS to match that of the bands image, you can add `orientation=vertical` flag to pyprocar.dosplot() function. 


```python

```
