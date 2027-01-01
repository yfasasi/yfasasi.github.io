---
title: "Standard DFT exchange-correlation functionals sometimes fail to accurately describe strongly correlated systems: A case for Hubbard U"
excerpt: "Effect of self-interaction error in d electrons on electronic band structure"
collection: portfolio
date: 2026-12-31
---

Strongly correlated systems are systems where electron-electron interactions are so strong that each electron cant be described independently of the others. They are mostly found in materials that have 3d or 4f electrons such as Transition Metal Oxides. 

In approximate DFT, electrons repel their own charge density and interact with them. Had it been DFT were exact, this spurious interaction typically wouldnt be possible. But because standard DFT imposes approximations to take care of the exchange correlation, electrons typically interact with themselves through repulsion. This is a well documented issues in Density Functional Theory(DFT) and is refer to as Self Interaction Error (SIE). 

When electrons spuriously behave this way, DFT codes naturally want to lower the energy. In an attempt to do this, electrons that'd usually localise on a d or f orbital tend to delocalise onto the other atoms in the crystal. Some adjustments need to be made to delocalise these electrons back onto the d orbital or f orbital in some cases. 

There are various ways to solve this problem. 

- One is using hybrid functionals (such as HSE06) rather than the standard GGA/LDA functionals. Hybrid functionals introduce some portion of the hartree fock exact exchange. But this is usually computationally expensive.
- Another way is using the standard GGA functional, but add a penalty term that penalizes fractional occupation of electrons. This is where Hubbard U comes in. This is cheaper. Adding Hubbard U localises the delocalised electrons.

# Are there any downsides of not penalising fractional electron occupations, in other word,  of not using Hubbard U?

The answer is yes. For highly correlated systems with d or f orbitals such as transition metal oxides, failure to use Hubbard U can:

- wrongly describe the electronic structure. In some cases, a material that is naturally a wide band gap insulator might come out to be narrow semiconductor or even mettallic.
- Underestimate magnetic moments.


Several DFT codes incorporate Hubbard U with different format. In some cases, the version of a code determine how to add this parameter. 

For the purpose of this notebook, we will approach this in two ways for a particular transition metal oxide - Nickel(II) oxide (NiO). NiO is antiferromagnetic below its neel temperature. It is known to be a wide band gap material with band gap of around 3 to 4 eV [NiO paper](https://spiral.imperial.ac.uk/server/api/core/bitstreams/c3759b3d-e15e-4e24-9081-2cbff345be5b/content).

- Part 1: Using DFT, We will examine the effect of not adding Hubbard U to localise the electrons back onto the $Ni2+$ 3d orbital. This will be reflected in how magnetic moments, lattice constant and the electronic structure are poorly described. There is a good chance that not using Hubbard will underestimate the lattice constant in addition to the well known bandgap problem typical of the GGA functionals.
- Part 2: For the 2nd part of this notebook, we will add the Hubbard U parameter and compare this with the results we obtained in part 1.
> The precise hubbard U value to be used is assumed to be unknown. We will loop over several values to see which one reproduces result that best compares with the literature values.
> Eventually, we resort to using the literature documented value of 6.2 from the [materials project hubbard U](https://docs.materialsproject.org/methodology/materials-methodology/calculation-details/gga+u-calculations/hubbard-u-values). Looping through several values and then plot individual band structure takes time.

Since NiO is known to be antiferromagnetic (AFM), the usual approach is to have enough Nickel atoms in the unit cell so we can assign diferent spin to each of them (Spin up and Spin down). All nickel atoms in NiO (AFM) are chemically identically, but magnetically distinct for the purpose of accurate AFM assignment. We assign spin up and spin down to either of the Nickel atom in the sublattice. This is done with the spin polarized calculation in Quantum Espresso and setting the `starting_magnetization` flag. A value of starting magnetization that is not zero is assign to the Ni2+ since its the one that carries the unpaired electrons (positive and negative values). And their tags will be Ni1 and Ni2 respectively while oxygen will not have a starting magnetization because its not a magnetic atom.

# Part 1: NiO DFT without Hubbard U correction


```python
from mp_api.client import MPRester
from pymatgen.io.ase import AseAtomsAdaptor as a3
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from pathlib import Path
import numpy as np,os,shutil

with MPRester() as mpr:
    structure = mpr.get_structure_by_material_id("mp-19009")

standard_structure = SpacegroupAnalyzer(structure,symprec=1e-5).get_primitive_standard_structure()


Bulk_NiO = a3.get_atoms(standard_structure)



Base_folder = Path.cwd()/"NiO_calculations_folder"
Base_folder.mkdir(exist_ok=True)


#vc_relax calculation first

bands_folder = Base_folder/"bands"

bands_folder.mkdir(exist_ok=True)

pseudos = {"Ni":"ni_pbe_v1.4.uspp.F.UPF","O":"o_pbe_v1.2.uspp.F.UPF"}

qe_input_dict = {"calculation":"vc-relax","ecutwfc":60,"ecutrho":600,"etot_conv_thr":1e-6,"forc_conv_thr":1e-7,
                 "conv_thr":1e-8,"pseudo_dir":str(list((Path.cwd().parent.parent.glob("**/*GBRV*")))[0]),"prefix":"NiO",
                 "outdir":str(bands_folder/"temp_vc_relax")}


from ase.io import read,write
import subprocess

write(bands_folder/"vc_relax.in",Bulk_NiO,format="espresso-in",pseudopotentials=pseudos,crystal_coordinates=True,kpts = (6,6,6),koffset=False,
      input_data = qe_input_dict)

with open(bands_folder/"vc_relax.in","r") as file_input,open(bands_folder/"vc_relax.out","w") as file_out:
    subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=file_input,stdout=file_out,check=True,text=True,cwd=bands_folder)
if "JOB DONE." in (bands_folder/"vc_relax.out").read_text(encoding="utf-8"):
    print("vc relax calculation is done. Extract the output file and proceed to full band calculation")

#scf calculation
from copy import deepcopy
scf_input_dict = deepcopy(qe_input_dict)

scf_input_dict.update({"calculation":"scf","nbnd":20,"outdir":str(bands_folder/"temp"),"occupations":"smearing","smearing":"gaussian","degauss":0.05,"prefix":"NiO"})

NiO_output = read(str(bands_folder/"vc_relax.out"),format="espresso-out",index=-1)

write(bands_folder/"scf.in",NiO_output,format="espresso-in",crystal_coordinates=True,kpts = (12,12,12),koffset=False,
      input_data = scf_input_dict,pseudopotentials=pseudos)


with open(bands_folder/"scf.in","r") as file_inp,open(bands_folder/"scf.out","w") as file_o:
    subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=file_inp,stdout=file_o,check=True,text=True,cwd=bands_folder)
if "JOB DONE." in (bands_folder/"scf.out").read_text(encoding="utf-8"):
    print("scf calculation is done. write the bands.in file immediately")

#bands.in calculation

lattice = NiO_output.cell.bandpath(pbc=True)

k_path_text_to_write = f"K_POINTS crystal_b\n{len(lattice.path.split(",")[0])}"

bands_input_dict = deepcopy(scf_input_dict)

bands_input_dict.update({"calculation":"bands","outdir":str(bands_folder/"temp"),"prefix":"NiO","nosym":True,"noinv":True})

for point in lattice.path.split(",")[0]:
    coordinates = lattice.special_points[point]
    labels = "\u0393" if "G" in point else point
    k_path_text_to_write+=f"\n{coordinates[0]:>7.4f} {coordinates[1]:>7.4f} {coordinates[2]:>7.4f} 30 ! {labels}"

write(bands_folder/"bands.in",NiO_output,format="espresso-in",crystal_coordinates=True,input_data = bands_input_dict,pseudopotentials=pseudos)

if "K_POINTS gamma" in (bands_folder/"bands.in").read_text(encoding = "utf-8"):
    content = (bands_folder/"bands.in").read_text(encoding="utf-8").replace("K_POINTS gamma",k_path_text_to_write)
    
(bands_folder/"bands.in").write_text(content,encoding="utf-8")

with open(bands_folder/"bands.in","r") as f,open(bands_folder/"bands.out","w") as fi:
    subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=f,stdout=fi,check=True,text=True,cwd=bands_folder)
if "JOB DONE." in (bands_folder/"bands.out").read_text(encoding="utf-8"):
    print("bands calculation is done. write the projwfc.in file immediately")  

#projwfc.in calculation

(bands_folder/"kpdos.in").write_text(f"""&PROJWFC\n
outdir = '{bands_folder/"temp"}',
prefix = 'NiO',
Emax = 13,
Emin = -13,
ngauss = 0,
degauss = 0.01,
DeltaE = 0.015,
filproj = 'NiO',
filpdos = 'NiO',
kresolveddos = .true.
/""")

with open(bands_folder/"kpdos.in","r") as fi_input,open(bands_folder/"kpdos.out","w") as fi_output:
    subprocess.run(["mpirun","-np","4",shutil.which("projwfc.x")],stdin=fi_input,stdout=fi_output,text=True,check=True,cwd=bands_folder)

#PDOS calculations.create a folder DOS

dos_folder = Base_folder/"dos"

dos_folder.mkdir(parents=True,exist_ok=True)

#we copy the entire temp folder from the bands dir

shutil.copytree(bands_folder/"temp",dos_folder/"temp",dirs_exist_ok=True)

for file in ["scf.in","scf.out"]:shutil.copy(dos_folder.parent/"bands"/file,dos_folder)


# NSCF calculation

nscf_input_dict = deepcopy(bands_input_dict)

nscf_input_dict.update({"calculation":"nscf","outdir":str(dos_folder/"temp"),"prefix":"NiO","nosym":False,"noinv":False})

write(dos_folder/"nscf.in",NiO_output,format="espresso-in",kpts = (18,18,18),koffset=False,pseudopotentials=pseudos,
      input_data = nscf_input_dict)

with open(dos_folder/"nscf.in","r") as fil_input,open(dos_folder/"nscf.out","w") as fil_output:
    subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=fil_input,stdout=fil_output,text=True,check=True,cwd=dos_folder)

# projwfc for DOS
(dos_folder/"pdos.in").write_text(f"""&PROJWFC\n
outdir = '{dos_folder/"temp"}',
prefix = 'NiO',
Emax = 13,
Emin = -13,
ngauss = 0,
degauss = 0.01,
DeltaE = 0.015,
filproj = 'NiO',
filpdos = 'NiO',
kresolveddos = .false.
/""")

with open(dos_folder/"pdos.in","r") as f_input,open(dos_folder/"pdos.out","w") as f_output:
    subprocess.run(["mpirun","-np","4",shutil.which("projwfc.x")],stdin=f_input,stdout=f_output,text=True,check=True,cwd=dos_folder)


```


      Cell In[84], line 80
        content = (bands_folder/"bands.in").read_text(encoding="utf-8").replace("K_POINTS gamma",k_path
                                                                                                       ^
    SyntaxError: incomplete input



# Pyprocar can be quite finicky. If you are getting errors about `QE_Parser has no attribute spd`..simply copy the `atomic_proj.xml` from the temp/.save/ folder into the band folder where you directed the code to find the files.You can also copy the entire .save folder inside the bands folder itself. Do the same for the dos if it complains about the dos also


```python
import pyprocar

from matplotlib import pyplot as plt

#fig,(ax1,ax2) = plt.subplots(1,2,figsize=(8,5),gridspec_kw = {"width_ratios":(4,5),"wspace":0.5})

pyprocar.bandsplot(code = "qe",
                   dirname=Path.cwd()/"NiO_calculations_folder"/"bands",
                   mode = "parametric",
                  elimit=[-13,13],
                  atoms = [0],
                  orbitals=[4,5,6,7,8], #plotting all the 5d orbitals of atom 1 which is the Nickel atom
                  )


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



    
![band_without_hubbard](/images/NiO_case_for_hubbard_U_6_1.png)
    





    (<Figure size 900x600 with 2 Axes>,
     <Axes: xlabel='K vector', ylabel='E - E$_F$ (eV)'>)



> At first glance, the band structure is metallic. This mean without Hubbard U, the band dispersion is falsely predicted to be a metal. Whereas, NiO is a wide band gap insulator


```python
from ase.dft.bandgap import bandgap

band_gap,vbm_details,cbm_details = bandgap(read(Path.cwd()/"NiO_calculations_folder"/"bands"/"scf.out",format="espresso-out",index=-1).calc)

print(f"The PBE predicted bandgap for NiO without Hubbard U is {band_gap:.4f}")






```

    The PBE predicted bandgap for NiO without Hubbard U is 0.0000


> As shown above, the band gap is reported to be zero. This is incorrect due to the omission of the Hubbard U

# Part 2: NiO DFT with Hubbard U correction

> According to published result, the true AFM ground state for NiO is the AFM-II. However, in this notebook, we will use the AFM-I which is less stable than the AFM-II but the physics we want to show is valid regardless. We want to see whether the addition of spin polarized calculation is capable of reducing the self interaction error that deprive NiO its true band gap.


```python
from ase.io import read, write
from ase.dft.kpoints import parse_path_string
from pathlib import Path
from copy import deepcopy
import subprocess, shutil

atoms = read(Path.cwd()/"NiO_calculations_folder"/"bands"/"vc_relax.out",format="espresso-out",
               index = -1) #reading the atomc output from a previous vc relax. we can start from here

#print(len(atoms))

#write(Path.cwd()/"NiO_calculations_folder"/"NiO.cif",atoms,format="cif") #if you want to visualize it in vesta

supercell_NiO = atoms * (2,1,1) # we want to make sure we have two Ni atoms in the unit cell to test the true AFM ordering of NiO

#write(Path.cwd()/"NiO_calculations_folder"/"NiO_AFM.cif",supercell_NiO,format="cif")

#print(len(NiO_AFM))

supercell_NiO.set_tags([1,0,2,0])

NiO_AFM = supercell_NiO.copy()

magmom = [2.0 if atom.tag==1 else -2.0 if atom.tag==2 else 0 for atom in NiO_AFM]

NiO_AFM.set_initial_magnetic_moments(magmom)

#vc-relax

Base_folder = Path.cwd()/"NiO_calculations_folder"
Base_folder.mkdir(exist_ok=True)


#vc_relax calculation first

AFM_bands_folder = Base_folder/"afm_bands"

AFM_bands_folder.mkdir(exist_ok=True)

pseudos = {"Ni":"ni_pbe_v1.4.uspp.F.UPF","O":"o_pbe_v1.2.uspp.F.UPF"}

hubbard_card = """HUBBARD {ortho-atomic}
U Ni-3d 6.2
U Ni1-3d 6.2"""

qe_input_dict = {"calculation":"vc-relax","ecutwfc":60,"ecutrho":600,"etot_conv_thr":1e-6,"forc_conv_thr":1e-7,
                 "conv_thr":1e-8,"pseudo_dir":str(list((Path.cwd().parent.parent.glob("**/*GBRV*")))[0]),"prefix":"NiO",
                 "outdir":str(AFM_bands_folder/"temp_vc_relax"),"nspin":2,"starting_magnetization(1)":0.7,
                "starting_magnetization(2)":0.0,"starting_magnetization(3)":-0.7}


from ase.io import read,write
import subprocess

write(AFM_bands_folder/"vc_relax.in",NiO_AFM,format="espresso-in",pseudopotentials=pseudos,crystal_coordinates=True,kpts = (6,6,6),koffset=False,
      input_data = qe_input_dict,additional_cards=hubbard_card)

with open(AFM_bands_folder/"vc_relax.in","r") as file_input,open(AFM_bands_folder/"vc_relax.out","w") as file_out:
    subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=file_input,stdout=file_out,check=True,text=True,cwd=AFM_bands_folder)
if "JOB DONE." in (AFM_bands_folder/"vc_relax.out").read_text(encoding="utf-8"):
    print("vc relax calculation is done. Extract the output file and proceed to full band calculation")

#scf calculation
from copy import deepcopy
scf_input_dict = deepcopy(qe_input_dict)

scf_input_dict.update({"calculation":"scf","nbnd":36,"outdir":str(AFM_bands_folder/"temp"),"occupations":"smearing","smearing":"gaussian","degauss":0.05,"prefix":"NiO"})

NiO_output = read(str(AFM_bands_folder/"vc_relax.out"),format="espresso-out",index=-1)

NiO_output.set_tags([1,0,2,0])

write(AFM_bands_folder/"scf.in",NiO_output,format="espresso-in",crystal_coordinates=True,kpts = (12,12,12),koffset=False,
      input_data = scf_input_dict,pseudopotentials=pseudos,additional_cards=hubbard_card)


with open(AFM_bands_folder/"scf.in","r") as file_inp,open(AFM_bands_folder/"scf.out","w") as file_o:
    subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=file_inp,stdout=file_o,check=True,text=True,cwd=AFM_bands_folder)
if "JOB DONE." in (AFM_bands_folder/"scf.out").read_text(encoding="utf-8"):
    print("scf calculation is done. write the bands.in file immediately")

#bands.in calculation


bands_input_dict = deepcopy(scf_input_dict)

bands_input_dict.update({"calculation":"bands","outdir":str(AFM_bands_folder/"temp"),"prefix":"NiO","nosym":True,"noinv":True})

lattice = NiO_output.cell.bandpath(pbc=True)

#print(lattice)

from ase.dft.kpoints import parse_path_string

k_path_text_to_write = f"K_POINTS crystal_b\n13"

for points in parse_path_string(lattice.path.replace(",","")):

    for point in points:
        coordinates = lattice.special_points[point]
        label = "\u0393" if "G" in point else point
        k_path_text_to_write+=f"\n{coordinates[0]:>7.4f} {coordinates[1]:>7.4f} {coordinates[2]:>7.4f} 30 ! {label}"

write(AFM_bands_folder/"bands.in",NiO_output,format="espresso-in",crystal_coordinates=True,input_data = bands_input_dict,pseudopotentials=pseudos,additional_cards=hubbard_card)

if "K_POINTS gamma" in (AFM_bands_folder/"bands.in").read_text(encoding = "utf-8"):
    content = (AFM_bands_folder/"bands.in").read_text(encoding="utf-8").replace("K_POINTS gamma",k_path_text_to_write)
    
(AFM_bands_folder/"bands.in").write_text(content,encoding="utf-8")

with open(AFM_bands_folder/"bands.in","r") as f,open(AFM_bands_folder/"bands.out","w") as fi:
    subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=f,stdout=fi,check=True,text=True,cwd=AFM_bands_folder)
if "JOB DONE." in (AFM_bands_folder/"bands.out").read_text(encoding="utf-8"):
    print("bands calculation is done. write the projwfc.in file immediately")  

#projwfc.in calculation

(AFM_bands_folder/"kpdos.in").write_text(f"""&PROJWFC\n
outdir = '{AFM_bands_folder/"temp"}',
prefix = 'NiO',
Emax = 18,
Emin = -18,
ngauss = 0,
degauss = 0.01,
DeltaE = 0.015,
filproj = 'NiO',
filpdos = 'NiO',
kresolveddos = .true.
/""")

with open(AFM_bands_folder/"kpdos.in","r") as fi_input,open(AFM_bands_folder/"kpdos.out","w") as fi_output:
    subprocess.run(["mpirun","-np","4",shutil.which("projwfc.x")],stdin=fi_input,stdout=fi_output,text=True,check=True,cwd=AFM_bands_folder)

#PDOS calculations.create a folder DOS

dos_folder = Base_folder/"afm_dos"

dos_folder.mkdir(parents=True,exist_ok=True)

#we copy the entire temp folder from the bands dir

shutil.copytree(AFM_bands_folder/"temp",dos_folder/"temp",dirs_exist_ok=True)

for file in ["scf.in","scf.out"]:shutil.copy(AFM_bands_folder/file,dos_folder)


# NSCF calculation

nscf_input_dict = deepcopy(bands_input_dict)

nscf_input_dict.update({"calculation":"nscf","outdir":str(dos_folder/"temp"),"prefix":"NiO","nosym":False,"noinv":False})

write(dos_folder/"nscf.in",NiO_output,format="espresso-in",kpts = (18,18,18),koffset=False,pseudopotentials=pseudos,
      input_data = nscf_input_dict,additional_cards=hubbard_card,crystal_coordinates=True)

with open(dos_folder/"nscf.in","r") as fil_input,open(dos_folder/"nscf.out","w") as fil_output:
    subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=fil_input,stdout=fil_output,text=True,check=True,cwd=dos_folder)

# projwfc for DOS
(dos_folder/"pdos.in").write_text(f"""&PROJWFC\n
outdir = '{dos_folder/"temp"}',
prefix = 'NiO',
Emax = 18,
Emin = -18,
ngauss = 0,
degauss = 0.01,
DeltaE = 0.015,
filproj = 'NiO',
filpdos = 'NiO',
kresolveddos = .false.
/""")

with open(dos_folder/"pdos.in","r") as f_input,open(dos_folder/"pdos.out","w") as f_output:
    subprocess.run(["mpirun","-np","4",shutil.which("projwfc.x")],stdin=f_input,stdout=f_output,text=True,check=True,cwd=dos_folder)
```

    BandPath(path='GLB1,BZGX,QFP1Z,LP', cell=[3x3], special_points={BB1FGLL1PP1P2QXZ}, kpts=[40x3])
    K_POINTS crystal_b
    13
     0.0000  0.0000  0.0000 30 ! Γ
     0.5000  0.0000  0.5000 30 ! L
     0.1250 -0.3750  0.3125 30 ! B1
     0.5000 -0.3125  0.3125 30 ! B
     0.5000  0.0000  0.0000 30 ! Z
     0.0000  0.0000  0.0000 30 ! Γ
     0.0000 -0.3438  0.3438 30 ! X
     0.3125 -0.3438  0.3125 30 ! Q
     0.0000 -0.5000  0.0000 30 ! F
     0.1875 -0.4688  0.0000 30 ! P1
     0.5000  0.0000  0.0000 30 ! Z
     0.5000  0.0000  0.5000 30 ! L
     0.8125  0.0000  0.4688 30 ! P



```python
import shutil
import pyprocar


bands_dir = "NiO_calculations_folder/afm_bands"
shutil.copy(f"{bands_dir}/temp/NiO.xml", f"{bands_dir}/")
shutil.copy(f"{bands_dir}/temp/NiO.save/atomic_proj.xml", f"{bands_dir}/")


pyprocar.bandsplot(
    code="qe",
    dirname=bands_dir,
    mode="plain",
    spins=[0, 1],
    colors=["blue", "red"],
    elimit=[-6, 8],
)

```

    /home/test_pc/miniconda3/envs/matsci/lib/python3.12/site-packages/tqdm/auto.py:21: TqdmWarning: IProgress not found. Please update jupyter and ipywidgets. See https://ipywidgets.readthedocs.io/en/stable/user_install.html
      from .autonotebook import tqdm as notebook_tqdm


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
    Plotting bands in plain mode



    
![Band_with_hubbard_correction](/images/NiO_case_for_hubbard_U_12_2.png)
    





    (<Figure size 900x600 with 1 Axes>,
     <Axes: xlabel='K vector', ylabel='E - E$_F$ (eV)'>)




```python

```
