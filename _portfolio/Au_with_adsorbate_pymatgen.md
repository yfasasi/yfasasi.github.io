---
title: Adsorption Energy Calculation for Bulk Gold (Au) Using the Python Material Genomics (Pymatgen) Part 2
excerpt: How to do adsorption energy calculation for bulk Metals with Pymatgen
date: 2026-12-25 14:00:00
tags:
- Pymatgen
- Quantum Espresso
---

In the earlier tutorial [accessible here](https://yfasasi.github.io/portfolio/Pt_adsorption_energy_calc/), we saw how to add adsorbate to a single bulk metal surface using the Atomic Simulation Enviroment (ASE). But in this notebook, we are going to see how to add adsorbates to a surface using Pymatgen. One advantage pymatgen has is that it allows us to automatically define adsorbate sites and test each of them to see which site better anchor our adsorbate. Sites such as `hollow`, `ontop`,`bridge` can be tested. Pymatgen uses the symmetry of the crystal to place these adsorbates and there are ways we can avoid duplicates when two sites are symmetry equivalent. 

Also, unlike in the previous notebook where we fixed the bottom Platinum with ASE FixAtoms, here we are going to fix the bulk bottom with selective_dynamics=True flag in pymatgen


```python
from ase.io import read,write
from pymatgen.io.ase import AseAtomsAdaptor as a3
from pymatgen.analysis.adsorption import AdsorbateSiteFinder
import os,numpy as np
from pathlib import Path
from ase.build import molecule,make_supercell,surface
from ase.spacegroup import crystal
from mp_api.client import MPRester

# We can import Au from materials project or construct one using the crystal function from ase.spacegroup

atom = crystal(symbols=["Au"],basis = [0,0,0],cellpar=[4.0781]*3+[90]*3,spacegroup=225,primitive_cell=True) #returns a one atom primitive cel instead
#of 4


#supercell construction can be done in various ways

#Au_supercell = make_supercell(Au_atom,np.diag([2,2,2])) #2x2x2 supercell

# or simple multiplication

Au_atom = surface(atom,indices = (1,1,0),layers=4)

Au_atom.center(vacuum=10,axis=2)

Au_supercell = Au_atom * (2,2,1)

Au_supercell.set_tags(None)

Au_bulk = a3.get_structure(Au_supercell) #convert to pymatgen atoms object because pymatgen will be used to place the adsorbate

adsorbate_finder = AdsorbateSiteFinder(Au_bulk,selective_dynamics=True) #create the adsorbate finder object and freeze all bottom Au, and leave the top one
adsorption_sites = adsorbate_finder.find_adsorption_sites(distance=2) #use a height of 2.0angstrom

print(adsorption_sites)
```

    {'ontop': [array([ 1.44182608,  1.44182608, 18.11715   ])], 'bridge': [array([ 2.88365216,  4.32547825, 18.11715   ]), array([ 2.88365216,  2.88365216, 18.11715   ])], 'hollow': [], 'all': [array([ 1.44182608,  1.44182608, 18.11715   ]), array([ 2.88365216,  4.32547825, 18.11715   ]), array([ 2.88365216,  2.88365216, 18.11715   ])]}


### The print statement above returns a python dictionary that contains the site alongside the identified coordinates. 

We can decide to use the ontop only, bridge only or hollow only or even loop through all the coordinates. The `all` combines all of hollow,bridge and ontop together. Its safe to discard it. 


```python
(Path.cwd()/"Au_with_adsorbates").mkdir(exist_ok=True)
adsorbates = {"NH3":a3.get_molecule(molecule("NH3")),
              "H2O":a3.get_molecule(molecule("H2O"))} #molecule("") is an ASE function used to build a molecule. so we convert it to pymatgen molecule
pseudos = {"Au":"au_pbe_v1.uspp.F.UPF","N":"n_pbe_v1.2.uspp.F.UPF","H":"h_pbe_v1.4.uspp.F.UPF","O":"o_pbe_v1.2.uspp.F.UPF"}
from copy import deepcopy
qe_input = {"calculation":"relax","ecutwfc":60,"ecutrho":600,"pseudo_dir":list((Path.cwd()).glob("*all_pbe*"))[0],"occupations":"smearing",
                   "smearing":"gaussian","degauss":0.05,"vdw_corr":"dft-d3","etot_conv_thr":1e-6,"forc_conv_thr":1e-7,"conv_thr":1e-8,"tprnfor":True,"tstress":False}
for site,coordinates in adsorption_sites.items():
    if site == "all":
        continue
    for idx,coord in enumerate(coordinates):
        
        for mole,ads in adsorbates.items():
            ads_copy=ads.copy()
            adsorbed_structures = adsorbate_finder.add_adsorbate(ads_copy,coord)
            qe_input_params = deepcopy(qe_input)
            qe_input_params.update({"prefix":f"Au_{mole}_{site}_{idx}"})
            qe_input_params.update({"outdir":Path.cwd()/"Au_with_adsorbates"/f"temp_{mole}_{site}_{idx}"}) #create different temp dir so files in temp doesnt overwrite each other
            #print(adsorbed_structures)
            write(Path.cwd()/"Au_with_adsorbates"/f"Bulk_Au_with_{mole}_{site}_{idx}.in",a3.get_atoms(adsorbed_structures),format="espresso-in",
                 crystal_coordinates=True,kpts = (2,2,1),koffset=False,pseudopotentials =pseudos,input_data = qe_input_params)
            import subprocess,shutil

            with open(Path.cwd()/"Au_with_adsorbates"/f"Bulk_Au_with_{mole}_{site}_{idx}.in","r") as file_in,open(Path.cwd()/"Au_with_adsorbates"/f"Bulk_Au_with_{mole}_{site}_{idx}.out","w") as file_out:
                

                subprocess.run([shutil.which("pw.x")],stdin=file_in,stdout=file_out,text=True,check=True,cwd=Path.cwd()/"Au_with_adsorbates")
```


```python
#Au only

#B Metal Only

Au_atom*=(2,2,1)

from ase.constraints import FixAtoms

Au_atom.set_constraint(FixAtoms([atom.index for atom in Au_atom if atom.tag>1]))

Au_only = Au_atom.copy()

(Path.cwd()/"Au_with_adsorbates"/"Metal_Only").mkdir(exist_ok=True)

qe_input_dict = {"calculation":"relax","outdir":Path.cwd()/"Au_with_adsorbates"/"temp","pseudo_dir":list(Path.cwd().parent.parent.glob("**/*all_pbe*"))[0],
                 "occupations":"smearing","smearing":"gaussian","degauss":0.05,"vdw_corr":"dft-d3","ecutwfc":60,"ecutrho":600,
                "etot_conv_thr":1e-6,"forc_conv_thr":1e-7,"conv_thr":1e-8,"tprnfor":True,"tstress":False}
pseudos = {"Au":"au_pbe_v1.uspp.F.UPF","N":"n_pbe_v1.2.uspp.F.UPF","H":"h_pbe_v1.4.uspp.F.UPF","O":"o_pbe_v1.2.uspp.F.UPF"}

write(Path.cwd()/"Au_with_adsorbates"/"Metal_Only"/"Bulk_Au110_relax.in",Au_only,format="espresso-in",crystal_coordinates=True,pseudopotentials=pseudos,kpts = (2,2,1),koffset=False,
      input_data = qe_input_dict)

with open(Path.cwd()/"Au_with_adsorbates"/"Metal_Only"/"Bulk_Au110_relax.in","r") as file_in,open(Path.cwd()/"Au_with_adsorbates"/"Metal_Only"/"Bulk_Au110_relax.out","w") as file_out:
        subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin = file_in,stdout=file_out,text=True,
                       check=True,cwd=Path.cwd()/"Au_with_adsorbates"/"Metal_Only")
```


```python
#Molecule (adsorbates) Only

(Path.cwd()/"/"Molecule_only").mkdir(exist_ok=True)

adsorbates = {"NH3":molecule("NH3"),
                  "H2O":molecule("H2O")}

qe_input_dict = {"calculation":"relax","outdir":Path.cwd()/"Au_with_adsorbates"/"Molecule_only"/"temp","pseudo_dir":list(Path.cwd().parent.parent.glob("**/*all_pbe*"))[0],
                 "occupations":"smearing","smearing":"gaussian","degauss":0.05,"vdw_corr":"dft-d3","ecutwfc":60,"ecutrho":600,
                "etot_conv_thr":1e-6,"forc_conv_thr":1e-7,"conv_thr":1e-8,"tprnfor":True,"tstress":False}

pseudos = {"Au":"au_pbe_v1.uspp.F.UPF","N":"n_pbe_v1.2.uspp.F.UPF","H":"h_pbe_v1.4.uspp.F.UPF","O":"o_pbe_v1.2.uspp.F.UPF"}
for mole,ads in adsorbates.items():
    ads_box = ads.copy()
    ads_box.set_cell([15,15,15])
    ads_box.center()
    qe_input_dict.update({"outdir":Path.cwd()/"Au_with_adsorbates"/"Molecule_only"/f"temp_{mole}"})
    write(Path.cwd()/"Au_with_adsorbates"/"Molecule_only"/f"{mole}.in",ads_box,format="espresso-in",crystal_coordinates=True,pseudopotentials=pseudos,kpts = (1,1,1),koffset=False,
          input_data = qe_input_dict)
    with open(Path.cwd()/"Au_with_adsorbates"/"Molecule_only"/f"{mole}.in","r") as file_input,open(Path.cwd()/"Au_with_adsorbates"/"Molecule_only"/f"{mole}.out","w") as file_output:
        subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=file_input,stdout=file_output,check=true,text=True,cwd=Path.cwd()/"Au_with_adsorbates"/"Molecule_only")
    
    
  
    
```

# Analysis


```python
adsorbates_with_metal_output_files = {"Au_NH3":[list((Path.cwd()/"Au_with_adsorbates"/"metal_molecule").glob("*NH3*_bridge*.out")),
                                                list((Path.cwd()/"Au_with_adsorbates"/"metal_molecule").glob("*NH3*_ontop*.out"))],
                                     "Au_H2O":[list((Path.cwd()/"Au_with_adsorbates"/"metal_molecule").glob("*H2O*_bridge*.out")),
                                                list((Path.cwd()/"Au_with_adsorbates"/"metal_molecule").glob("*H2O*_ontop*.out"))]}

print(adsorbates_with_metal_output_files["Au_H2O"])
```

    [[PosixPath('/mnt/c/Users/Test_PC/DFT_Projects/Au_with_adsorbates/metal_molecule/Bulk_Au_with_H2O_bridge_0.out'), PosixPath('/mnt/c/Users/Test_PC/DFT_Projects/Au_with_adsorbates/metal_molecule/Bulk_Au_with_H2O_bridge_1.out')], [PosixPath('/mnt/c/Users/Test_PC/DFT_Projects/Au_with_adsorbates/metal_molecule/Bulk_Au_with_H2O_ontop_0.out')]]



```python
from pathlib import Path


base_dir = Path.cwd() / "Au_with_adsorbates"
adsorbates_with_metal_output_files = {"Au_NH3": sorted((base_dir / "metal_molecule").glob("*NH3*.out")),"Au_H2O": sorted((base_dir / "metal_molecule").glob("*H2O*.out"))}
from ase.io import read
E_metal = read(next((base_dir / "Metal_Only").glob("*.out")), format="espresso-out", index=-1).get_potential_energy()
E_NH3 = read(base_dir / "molecule_only" / "NH3.out", format="espresso-out", index=-1).get_potential_energy()
E_H2O = read(base_dir / "molecule_only" / "H2O.out", format="espresso-out", index=-1).get_potential_energy()

dictionary_energies = {"Au_NH3": E_NH3, "Au_H2O": E_H2O}

for mol, files in adsorbates_with_metal_output_files.items():
    print(f"--- {mol} ===")
    for filepath in files:
        E_total = read(filepath, format="espresso-out", index=-1).get_potential_energy()
        E_ads = E_total - (E_metal + dictionary_energies[mol])
        print(f"{filepath.name}: Total_E = {E_total:.4f} eV | E_ads = {E_ads:.4f} eV")

```

    --- Au_NH3 ===
    Bulk_Au_with_NH3_bridge_0.out: Total_E = -25357.9719 eV | E_ads = -0.2753 eV
    Bulk_Au_with_NH3_bridge_1.out: Total_E = -25357.9598 eV | E_ads = -0.2633 eV
    Bulk_Au_with_NH3_ontop_0.out: Total_E = -25357.9937 eV | E_ads = -0.2972 eV
    --- Au_H2O ===
    Bulk_Au_with_H2O_bridge_0.out: Total_E = -25506.9483 eV | E_ads = -0.2018 eV
    Bulk_Au_with_H2O_bridge_1.out: Total_E = -25506.9459 eV | E_ads = -0.1993 eV
    Bulk_Au_with_H2O_ontop_0.out: Total_E = -25506.9044 eV | E_ads = -0.1578 eV


# Conclusion:

Both adsorbates bind weakly to the Au(110) surface. However, NH3 binds more especially at the `ontop` position. What this means is that the most favorable position for NH3 on the surface is at the ontop position. The more negative the adsorption energy, the more favorable is that position.


```python

```
