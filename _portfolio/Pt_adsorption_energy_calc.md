---
title: Adsorption Energy Calculation for Platinum(110) surface using the Atomic Simulation Environment(ASE) Package Part 1
excerpt: Adsorption Energy calculation using ASE inside Jupyter Notebook
date: 2026-12-25 08:00:00
tags:
- ASE
- Adsorption Energy
- Jupyter Notebook
---

Adsorbates used: NH3 and H2O

***(1)*** The (110) surface is the most thermodynamically stable surface for Bulk Pt. The `surface` function from ASE was used to cut the (110) and produce 4 layers. Then a supercell was constructed to extend the surface 2 more times along the x axis, 2 more times along the y axis, and just once along the z axis because we already have 4 layers. This is to provide enough surface area for the adsorbates to sit on the Pt so their periodic images dont interact with each other. Then the entire surface was centered in the simulation box to keep the adorbate and the Pt floating.

We set the constraints for faster relaxation. The constraint was set in such a way that all the bottom 3 layers were fixed so they wont move, and the top layer is let to relax with the adsorbate to simulate bulk-like adsorption. 

The adsorbates were also properly rotated, with the ASE `rotate` function, in the box so that the electronegative atoms (N and O) sit directly on top of the Pt. The the `add_adsorbate` function from ASE was used to place the adsorbate at a fixed height of 2.5 angstrom. Note that you might want to experiment with other heights as this can affect the result. But for the purpose of this current tutorial, a height of 2.5 angstrom was simply used.

To allow the adsorbate to sit properly, we get the x and y coordinates of the topmost Pt atom, and then place the adsorbate right there at the specified height. 

The the input file was created and the submitted.

`Relax` calculation where the atomic positions are only allowed to move rather than the box lenght is chosen here because we do not deliberately want to collapse the vacuum set for the box. If we allow the box to also change, the vacuum collapse, and that wont work well for the isolated we deliberately place in the box to calculate the adsorption energy $$E_{\text{ads}} = E_{\text{adsorbate + metal}} - \left( E_{\text{metal}} + E_{\text{adsorbate}} \right)$$





***(2)*** The calculation was divided into three parts:
- Part A: Adsorbate on metal calculation
- Part B: Metal Only
- Part C: molecule only

Then the final relaxed energies were obtained and the adsorption energy is the calculated using the formula below:

$$E_{\text{ads}} = E_{\text{adsorbate + metal}} - \left( E_{\text{metal}} + E_{\text{adsorbate}} \right)$$

where:
- **<i>E</i><sub>ads</sub>**: Adsorption energy (negative values mean exothermic, favorable binding)
- **<i>E</i><sub>adsorbate + metal</sub>**: Total relaxed energy of the adsorbate bound to the metal slab (Part A)
- **<i>E</i><sub>metal</sub>**: Total relaxed energy of the clean metal slab (Part B)
- **<i>E</i><sub>adsorbate</sub>**: Total relaxed energy of the isolated molecule (Part C)

**Important note on vander Waals correction used in the calculation**

Standard exchange correlational functional such as PBE doesnt describe the long range electron correlation. This causes them to miss attractive dispersion forces that bind molecules on metal surfaces. To add this back, we use the any of the grimme's dispersion correction such as grimme-d3. And we maintain this across the 3 calculations (even for the isolated molecule on its own) otherwise the energy we obtain will not be comparable and we wont be able to effectively subtract them. 


**Note on File and directory creations**:
- My pseudpotentials file is located inside the DFT_Projects folder where the entire calculation was done. The each individual folder was created inside this DFT_Projects folder. There are three more folders in there: Pt_with_adsorbates (where the all the relax input and output files for isolated molecules on Pt wwere saved), Molecule_only folder (where all the relaxed input and output files for the isolated gas molecules were saved) and the Meta_only folder where the relax files for the bulk Pt metal alone was saved.
- This explain why the files and directories were nested the way they are in this notebook. You can create your own files and directory diferently but the calculation generally stays the same. The pathlib module effectively ensures anyone runnung the calulation dont face any issues concerning forward or backward slashes on either Windoes/Mac/linux.

![VESTA image of NH3 on PT(110) after relaxation](/images/relaxed_Nh3_pt.png)


```python
#A Pt with adsorbates
from ase.io import read,write
from ase import Atoms,Atom
import os,numpy as np
from ase.constraints import FixAtoms
from pymatgen.io.ase import AseAtomsAdaptor as a3

from mp_api.client import MPRester
from pathlib import Path
from ase.build import add_adsorbate,surface,molecule

with MPRester() as mpr:
    structure = mpr.get_structure_by_material_id("mp-126",conventional_unit_cell=False)

Bulk_Pt = surface(a3.get_atoms(structure),indices=(1,1,0),layers=4)

Bulk_Pt*=(2,2,1)

(Path.cwd()/"Pt_with_adsorbates").mkdir(exist_ok=True)
Bulk_Pt.center(vacuum=10,axis=2) 

Bulk_Pt.set_constraint(FixAtoms([atom.index for atom in Bulk_Pt if atom.tag>1]))

adsorbate_dict = {"NH3":molecule("NH3"),
                  "H2O":molecule("H2O")}
#top_Pt_idx = [atom.index for atom in Bulk_Pt if atom.symbol=="Pt" and atom.position[2]>np.median([atom.position[2] for atom in Bulk_Pt])]


top_Pt_idx = np.argmax([atom.position[2] for atom in Bulk_Pt if atom.symbol=="Pt"])
from copy import deepcopy
qe_input_dict = {"calculation":"relax","outdir":Path.cwd()/"Pt_with_adsorbates"/"temp","pseudo_dir":list(Path.cwd().glob("*all_pbe*"))[0],
                 "occupations":"smearing","smearing":"gaussian","degauss":0.05,"vdw_corr":"dft-d3","ecutwfc":60,"ecutrho":600}
pseudos = {"Pt":"pt_pbe_v1.4.uspp.F.UPF","N":"n_pbe_v1.2.uspp.F.UPF","H":"h_pbe_v1.4.uspp.F.UPF","O":"o_pbe_v1.2.uspp.F.UPF"}
input_dict = deepcopy(qe_input_dict)
#print(top_Pt_idx)
x_position = [Bulk_Pt[top_Pt_idx].position[0]][0]

y_position = [Bulk_Pt[top_Pt_idx].position[1]][0]

for name,mole in adsorbate_dict.items():
    mole.rotate("x",180)
    Pt_Bulk = Bulk_Pt.copy()
    add_adsorbate(Pt_Bulk,adsorbate_dict[name],height=2.5,position = (x_position,y_position),
                  mol_index = [atom.index for atom in adsorbate_dict[name] if atom.symbol in ["N","O"]])

    write(Path.cwd()/"Pt_with_adsorbates"/f"Bulk_Pt110_{name}.in",Pt_Bulk,format="espresso-in",crystal_coordinates=True,kpts = (2,2,1),
          koffset=False,input_data=input_dict,pseudopotentials = pseudos)
    
    with open(Path.cwd()/"Pt_with_adsorbates"/f"Bulk_Pt110_{name}.in","r") as file_in,open(Path.cwd()/"Pt_with_adsorbates"/f"Bulk_Pt110_{name}.out","w") as file_out:
        subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin = file_in,stdout=file_out,text=True,
                       check=True,cwd=Path.cwd()/"Pt_with_adsorbates")
        
```

    Retrieving MaterialsDoc documents: 100%|██████████████████████████████████████████████| 1/1 [00:00<00:00, 10645.44it/s]
    [DESKTOP-PT7N1IK:46483] mca_base_component_repository_open: unable to open mca_btl_openib: librdmacm.so.1: cannot open shared object file: No such file or directory (ignored)
    [DESKTOP-PT7N1IK:46484] mca_base_component_repository_open: unable to open mca_btl_openib: librdmacm.so.1: cannot open shared object file: No such file or directory (ignored)
    [DESKTOP-PT7N1IK:46482] mca_base_component_repository_open: unable to open mca_btl_openib: librdmacm.so.1: cannot open shared object file: No such file or directory (ignored)
    [DESKTOP-PT7N1IK:46485] mca_base_component_repository_open: unable to open mca_btl_openib: librdmacm.so.1: cannot open shared object file: No such file or directory (ignored)
    --------------------------------------------------------------------------
    WARNING: Linux kernel CMA support was requested via the
    btl_vader_single_copy_mechanism MCA variable, but CMA support is
    not available due to restrictive ptrace settings.
    
    The vader shared memory BTL will fall back on another single-copy
    mechanism if one is available. This may result in lower performance.
    
      Local host: DESKTOP-PT7N1IK
    --------------------------------------------------------------------------
    [DESKTOP-PT7N1IK:46478] 3 more processes have sent help message help-btl-vader.txt / cma-permission-denied
    [DESKTOP-PT7N1IK:46478] Set MCA parameter "orte_base_help_aggregate" to 0 to see all help / error messages



```python
#B Metal Only

Pt_only = Bulk_Pt.copy()

(Path.cwd()/"Metal_Only").mkdir(exist_ok=True)

qe_input_dict = {"calculation":"relax","outdir":Path.cwd()/"Pt_with_adsorbates"/"temp","pseudo_dir":list(Path.cwd().parent.parent.glob("*all_pbe*"))[0],
                 "occupations":"smearing","smearing":"gaussian","degauss":0.05,"vdw_corr":"dft-d3","ecutwfc":60,"ecutrho":600}
pseudos = {"Pt":"pt_pbe_v1.4.uspp.F.UPF","N":"n_pbe_v1.2.uspp.F.UPF","H":"h_pbe_v1.4.uspp.F.UPF","O":"o_pbe_v1.2.uspp.F.UPF"}

write(Path.cwd()/"Metal_Only"/"Bulk_Pt110_relax.in",Pt_only,format="espresso-in",crystal_coordinates=True,pseudopotentials=pseudos,kpts = (2,2,1),koffset=False,
      input_data = qe_input_dict)

with open(Path.cwd()/"Metal_Only"/"Bulk_Pt110_relax.in","r") as file_in,open(Path.cwd()/"Metal_Only"/"Bulk_Pt110_relax.out","w") as file_out:
        subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin = file_in,stdout=file_out,text=True,
                       check=True,cwd=Path.cwd()/"Metal_Only")

```


```python
#Molecule (adsorbates) Only

(Path.cwd()/"Molecule_only").mkdir(exist_ok=True)

adsorbates = {"NH3":molecule("NH3"),
                  "H2O":molecule("H2O")}

qe_input_dict = {"calculation":"relax","outdir":Path.cwd()/"Molecule_only"/"temp","pseudo_dir":list(Path.cwd().parent.parent.glob("**/*all_pbe*"))[0],
                 "occupations":"smearing","smearing":"gaussian","degauss":0.05,"vdw_corr":"dft-d3","ecutwfc":60,"ecutrho":600}

pseudos = {"Pt":"pt_pbe_v1.4.uspp.F.UPF","N":"n_pbe_v1.2.uspp.F.UPF","H":"h_pbe_v1.4.uspp.F.UPF","O":"o_pbe_v1.2.uspp.F.UPF"}
for mole,ads in adsorbates.items():
    ads_box = ads.copy()
    ads_box.set_cell([15,15,15])
    ads_box.center()
    qe_input_dict.update({"outdir":Path.cwd()/"Molecule_only"/f"temp_{mole}"})
    write(Path.cwd()/"Molecule_only"/f"{mole}.in",ads_box,format="espresso-in",crystal_coordinates=True,pseudopotentials=pseudos,kpts = (1,1,1),koffset=False,
          input_data = qe_input_dict)
    with open(Path.cwd()/"Molecule_only"/f"{mole}.in","r") as file_input,open(Path.cwd()/"Molecule_only"/f"{mole}.out","w") as file_output:
        subprocess.run(["mpirun","-np","4",shutil.which("pw.x")],stdin=file_input,stdout=file_output,check=true,text=True,cwd=Path.cwd()/"Molecule_only")
    
    
  
    
```

# Analysis


```python
adsorbate_with_metal_output_files = {"Pt_NH3":read(list((Path.cwd()/"Pt_with_adsorbates").glob("*NH3*.out"))[0],index = -1,format="espresso-out"),
                                     "Pt_H2O":read(list((Path.cwd()/"Pt_with_adsorbates").glob("*H2O*.out"))[0],index = -1,format="espresso-out")}

Metal_only_output_files = read(list((Path.cwd()/"Metal_only").glob("*.out"))[0],index =-1,format="espresso-out")

Molecule_only_output_files = {"NH3":read(list((Path.cwd()/"Molecule_only").glob("*NH3*.out"))[0],index = -1,format="espresso-out"),
                              "H2O":read(list((Path.cwd()/"Molecule_only").glob("*H2O*.out"))[0],index = -1,format="espresso-out")}

NH3_on_Pt_adsorption_energy = adsorbate_with_metal_output_files["Pt_NH3"].get_potential_energy() - (Molecule_only_output_files["NH3"].get_potential_energy() +
                                                                                                    Metal_only_output_files.get_potential_energy())

print("-"*70)
print(f"The adsorption energy (Eads) of NH3 on Pt(110) is: {NH3_on_Pt_adsorption_energy:.5f} eV")

print("-"*70)

print("")

print("="*70)

H2O_on_Pt_adsorption_energy = adsorbate_with_metal_output_files["Pt_H2O"].get_potential_energy() - (Molecule_only_output_files["H2O"].get_potential_energy() +
                                                                                                    Metal_only_output_files.get_potential_energy())
print(f"The adsorption energy (Eads) of H2O on Pt(110) is: {H2O_on_Pt_adsorption_energy:.5f} eV")

```

    ----------------------------------------------------------------------
    The adsorption energy (Eads) of NH3 on Pt(110) is: -1.06437 eV
    ----------------------------------------------------------------------
    
    ======================================================================
    The adsorption energy (Eads) of H2O on Pt(110) is: -0.20575 eV


**Conclusion: NH3 is more strongly binded to Pt(110) than H2O**


```python

```
