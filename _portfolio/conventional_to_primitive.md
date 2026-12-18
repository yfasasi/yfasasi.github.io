---
title: "How to convert periodic crystals from Standard conventional unit cell to Primitive unit cell for faster DFT calculations"
excerpt: "Step-by-Step guide to converting conventional cell to primitive unit cell for DFT calculation"
collection: portfolio
date: 2026-12-18
tags:
 - ASE
 - Pymatgen
 - Spglib
 - primitive
 - conventional
---


# This notebook shows how to convert a periodic crystal from the standard conventional unit cell into the primitive unit cell for DFT calculation

There are various reasons one might not want to use the conventional unit cell in periodic DFT calculation. One is that is the conventional unit cell is often too large because it contains more atoms. The primitive unit cell of the same crystal has less atoms. While the primitive unit cell contains exactly one lattice point and can sometimes hide some symmetry, it is still able to define the crystal in a way that makes meaningful sense.

> Sometimes, the primitive and conventional unit cells are the same. This is when you have a primitive lattice centering. Hexagonal spacegroup is an example of this situation.

1. One way is passing the flag `primitive_cell = True` to the crystal function in ASE when you define the bulk crystal. For instance, the conventional unit cell of Germanium has 16 atoms, whereas the primitive unit cell has 2. Also note that when you reduce the box from the conventional cell to the base primitive, the cell lenght can change, and often do. This is normal as the code needs to calculate a new cell that fit the current reduction.


```python
from ase.spacegroup import crystal

Bulk_Ge = crystal(symbols="Ge",basis = [1/8,1/8,1/8], spacegroup =227 ,cellpar=[5.6574]*3+[90]*3,setting = 2,primitive_cell=True)

print(Bulk_Ge)
```

    Atoms(symbols='Ge2', pbc=True, cell=[[0.0, 2.8287, 2.8287], [2.8287, 0.0, 2.8287], [2.8287, 2.8287, 0.0]], spacegroup_kinds=...)
    

2. The second way is using the spglib. You can find a detailed tutorial on how to use the spglib for crystal symmetry identification here [spglib_for_crystal_symmetry](https://yfasasi.github.io/portfolio/symmetry_analysis_spglib/).
* To use the spglib, you will need to collect three information from your crystal: **(1) Lattice (which is just the cell vector)** **(2) Positions** **(3) numbers** and write them as a python tuple 


```python
import spglib
from ase import Atoms,Atom

Ge_bulk = crystal(symbols="Ge",basis = [1/8,1/8,1/8], spacegroup =227 ,cellpar=[5.6574]*3+[90]*3,setting = 2)

print(len(Ge_bulk))

cell_tuple = (Ge_bulk.cell, Ge_bulk.get_scaled_positions(),Ge_bulk.get_atomic_numbers())

primitive_Ge = spglib.find_primitive(cell_tuple,symprec=1e-5)

print(primitive_Ge)


```

    8
    (array([[0.    , 2.8287, 2.8287],
           [2.8287, 0.    , 2.8287],
           [2.8287, 2.8287, 0.    ]]), array([[0.75, 0.75, 0.75],
           [0.5 , 0.5 , 0.5 ]]), array([32, 32], dtype=int32))
    

The `primitive_Ge` is currently in the form of (lattice,position,numbers). We need to convert it back into a crystal by wrapping these descriptors inside a function that can convert them back into a periodic system. One such function is the `Atoms` function in ASE


```python
(lattice,positions,numbers) = primitive_Ge

atoms = Atoms(cell=lattice,scaled_positions=positions,numbers=numbers,pbc=True)

print(atoms)
```

    Atoms(symbols='Ge2', pbc=True, cell=[[0.0, 2.8287, 2.8287], [2.8287, 0.0, 2.8287], [2.8287, 2.8287, 0.0]])
    

You can write the atoms object as a CIF, VASP or quantum espresso input file for DFT calculation. 


```python
import os
from ase.io import write
write(os.path.join(os.getcwd(),"primitive_Ge.cif"),atoms,format="cif")

with open("./primitive_Ge.cif","r") as f:
    print(f.read(2000))
```

    data_image0
    _chemical_formula_structural       Ge2
    _chemical_formula_sum              "Ge2"
    _cell_length_a       4.000385903884774
    _cell_length_b       4.000385903884774
    _cell_length_c       4.000385903884774
    _cell_angle_alpha    60.00000000000001
    _cell_angle_beta     60.00000000000001
    _cell_angle_gamma    60.00000000000001
    
    _space_group_name_H-M_alt    "P 1"
    _space_group_IT_number       1
    
    loop_
      _space_group_symop_operation_xyz
      'x, y, z'
    
    loop_
      _atom_site_type_symbol
      _atom_site_label
      _atom_site_symmetry_multiplicity
      _atom_site_fract_x
      _atom_site_fract_y
      _atom_site_fract_z
      _atom_site_occupancy
      Ge  Ge1       1.0  0.7500000000000001  0.7500000000000001  0.7500000000000001  1.0000
      Ge  Ge2       1.0  0.5  0.5  0.5  1.0000
    
    

> Note that in the CIF file, the spacegroup was written as `P1` Thats totally ok, It is just how ASE always choose to write a CIF file because it lists all atoms explicitly (Ge1, Ge2) so that other software tools or visualizers do not duplicate the atoms unneccessarily. It doesnt mean the spacegroup of the atoms in the file has change to P1. The spacegroup in there still remain the actual spacegroup define from the input atoms.
> You can confirm the actual spacegroup in the CIF file


```python
from ase.io import read
cif_file = read("./primitive_Ge.cif",format="cif")

from spglib import get_symmetry_dataset

spg_check = get_symmetry_dataset((cif_file.cell,cif_file.get_scaled_positions(),cif_file.get_atomic_numbers()),symprec=1e-5)

print(spg_check.international)
```

    Fd-3m
    

So, the actual spacegroup still remains a face centered not P1

3. Another method that can be use for converting a standard conventional unit cell into the primitive unit cell is to use the `Pymatgen SpacegroupAnalyzer` [Pymatgen](https://pymatgen.org/pymatgen.symmetry.html). 


```python
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
from pymatgen.io.ase import AseAtomsAdaptor as converter
Ge_bulk = crystal(symbols="Ge",basis = [1/8,1/8,1/8], spacegroup =227 ,cellpar=[5.6574]*3+[90]*3,setting = 2)

pymatgen_atoms = converter.get_structure(Ge_bulk) #we need to convert the ase atoms object to a pymatgen atoms object first

spacegrp = SpacegroupAnalyzer(pymatgen_atoms,symprec=1e-5)

primitive_unit_Ge = spacegrp.get_primitive_standard_structure()

print(primitive_unit_Ge)
```

    Full Formula (Ge2)
    Reduced Formula: Ge
    abc   :   4.000386   4.000386   4.000386
    angles:  60.000000  60.000000  60.000000
    pbc   :       True       True       True
    Sites (2)
      #  SP       a     b     c
    ---  ----  ----  ----  ----
      0  Ge    0.75  0.75  0.75
      1  Ge    0.5   0.5   0.5
    

You can write the pymatgen primitive_unit_Ge object directly into a cif


```python
primitive_unit_Ge.to(os.path.join("./","pymatgen_prim_Ge.cif"),fmt="cif")
```




    "# generated using pymatgen\ndata_Ge\n_symmetry_space_group_name_H-M   'P 1'\n_cell_length_a   4.00038590\n_cell_length_b   4.00038590\n_cell_length_c   4.00038590\n_cell_angle_alpha   60.00000000\n_cell_angle_beta   60.00000000\n_cell_angle_gamma   60.00000000\n_symmetry_Int_Tables_number   1\n_chemical_formula_structural   Ge\n_chemical_formula_sum   Ge2\n_cell_volume   45.26793327\n_cell_formula_units_Z   2\nloop_\n _symmetry_equiv_pos_site_id\n _symmetry_equiv_pos_as_xyz\n  1  'x, y, z'\nloop_\n _atom_site_type_symbol\n _atom_site_label\n _atom_site_symmetry_multiplicity\n _atom_site_fract_x\n _atom_site_fract_y\n _atom_site_fract_z\n _atom_site_occupancy\n  Ge  Ge0  1  0.75000000  0.75000000  0.75000000  1\n  Ge  Ge1  1  0.50000000  0.50000000  0.50000000  1\n"




```python
import crystal_toolkit 
primitive_unit_Ge
```


    ---------------------------------------------------------------------------

    NameError                                 Traceback (most recent call last)

    Cell In[4], line 2
          1 import crystal_toolkit
    ----> 2 primitive_unit_Ge
    

    NameError: name 'primitive_unit_Ge' is not defined



```python

```
