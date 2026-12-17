---
title: "How to use the spglib package to carry out full symmetry analysis of a periodic crystal"
excerpt: "Step-by-step guide to installing spglib and carrying out full symmetry analysis of periodic crystals, from finding space groups to converting between standard and primitive cells."
collection: portfolio
date: 2026-12-17
tags:
  - ASE
  - Spglib
---
This notebook uses the [`spglib`](https://spglib.readthedocs.io/en/stable/)  python package to carry out full symmetry analysis of a periodic system. The spglib is a python package maintained by Atsushi Togo. The package can be installed with `pip install spglib`

Under the hood, the package define crystal using a combination of:
* **Cell:** which defines the lattice vectors in unit of angstrom of the material
* **Positions** (or scaled_positions): which define the position of the material within the standard or the primitive unit cell. The scaled_positions keyword is given in fractional_coordinates
* **numbers**: which usually define the atomic number of the crystal


At least three descriptors must be present to properly define a crystal. Usually, I use these three. But the following are also valid descriptors:

* **symbols**: which define the symbols
* **magmom**: which defines the magnetic moments of the crystal especailly for magnetic materials

The good news is spglib work pretty well with the atomic simulation enviroment (`ASE`). We can define these descriptors using standdard ASE `get_` methods.  

This notebook properly examines how to do full symmetry analysis of a periodic system ranging from spacegroup to converting between standadrd conventional cell to small primitive unit cell.


```python
import spglib #if you have not installed the package, simply do it with pip install spglib
from spglib import get_symmetry_dataset #This wrapper allows us to access a whole lot of symmetry related parameters as will soon see
from ase import Atoms,Atom
from ase.spacegroup import crystal #If you have access to the ICSD, this can be used to build a bulk material from known parameters
```

There are various ways to see how the spglib works to determine the underlying crystal symmetry. First, we can build a bulk crystal using the ASE crystal function, perturb,dope,replace or substitute or do any anything at all that is capable of changing the symmetry of the bulk crystal, then use the spglib to determine whether the symmetry has changed or not. Usually, when the underlying symmetry changes, it is often accompanied by changes in various other settings such as the wyckoffs letters, spacegroup number (international number),hall number etc.

For example, lets consider the bulk `Germanium (Ge)` which was the first semiconductor material that started the transistor revolution before Silicon (Si) became a thing. 

* Germanium (Ge) crystalizes in the `diamond cubic crystal system` with `spacegroup number 227` and the `hermann manguin symbol (HMS) is F d -3 m Z.`
* These information were obtained from the ICSD from the list of standardized reported experimental data.
* We will use the spglib to confirm them, modify the bulk Ge and watch in real time how spglib package can be used to monitor chnages in symmetry.
* This is especially handle in DFT calculations where we want to make sure the symmetry do not change from the starting one, or to ensure that the DFT calculation actually nudge the symmetry a little to where we hope it should be


```python
Bulk_Ge = crystal(symbols="Ge",basis = [1/8,1/8,1/8], spacegroup =227 ,cellpar=[5.6574]*3+[90]*3)

""" The cellpar is the reported lattice parameters. basis is the atomic position"""

print(len(Bulk_Ge))
```

    16
    

A diamond cubic crystal system like Si or Ge should have 8 atoms in its standdard conventional unit cell but the above says 16. This is because from the ICSD where the Ge was pulled from, the HMS was reported as `S` at the back of the full spacegroup. This means the origin is placed at an inversion center (centrosymmetric), and the setting is not 1 but 2. We can add the `setting` to the ASE crystal function so it can return the standard conventional 8 atoms cell


```python
Bulk_Ge = crystal(symbols="Ge",basis = [1/8,1/8,1/8], spacegroup =227 ,cellpar=[5.6574]*3+[90]*3,setting = 2)

print(len(Bulk_Ge))
```

    8
    

Now lets use the spglib package to analyse the symmetry before go ahead to modify the initial bulk crystal. 
* Spglib collect infomation as a tuple of (cell,scaled_positions,numbers). We will collect the cell, scaled_positions and the atomic number of the Bulk Ge this way


```python
Ge_tuple_info = (cell=Bulk_Ge.cell,scaled_positions=Bulk_Ge.get_scaled_positions(),numbers=Bulk_Ge.get_atomic_numbers())
```


      Cell In[4], line 1
        Ge_tuple_info = (cell=Bulk_Ge.cell,scaled_positions=Bulk_Ge.get_scaled_positions(),numbers=Bulk_Ge.get_atomic_numbers())
                         ^
    SyntaxError: invalid syntax. Maybe you meant '==' or ':=' instead of '='?
    


That doesnt work. Python quirks. maybe we can remove the equal to sign and rewrite


```python
Ge_tuple_info = (Bulk_Ge.cell,Bulk_Ge.get_scaled_positions(),Bulk_Ge.get_atomic_numbers())

"""Now we can unpack the tuple into separate variables"""

(lattice,scaled_positions,numbers) = Ge_tuple_info #This might be useful later

"""lattice holds the three cell parameters, scaled_position holds the atomic coordinates and numbers hold the atomic number of the Ge atoms"""

symmetry_packets = get_symmetry_dataset(Ge_tuple_info,symprec=1e-5) 

"""The symprec keyword control how strict the symmetry search is. Too strict? or Too low? it might actual. You can experiment with various symprec to"""
"""see which one reports your parameters better"""

print(f"The spacegroup symbol of Bulk_Ge is {symmetry_packets.international}")

print(f"The wyckoffs symbols of Bulk_Ge is {symmetry_packets.wyckoffs}")

print(f"The hall symbol of Bulk_Ge is {symmetry_packets.hall}")

print(f"The hall number of Bulk_Ge is {symmetry_packets.hall_number}")

print(f"The spacegroup number of Bulk_Ge is {symmetry_packets.number}")


```

    The spacegroup symbol of Bulk_Ge is Fd-3m
    The wyckoffs symbols of Bulk_Ge is ['b', 'b', 'b', 'b', 'b', 'b', 'b', 'b']
    The hall symbol of Bulk_Ge is F 4d 2 3 -1d
    The hall number of Bulk_Ge is 525
    The spacegroup number of Bulk_Ge is 227
    

***Note that the wyckoffs here is reported as b and not a. Both a and b are actually correct depending on the origin the software is using***

There are couple ways to change the symmetry:
* **Change some random number number of Ge with different atoms, for instance with Platinum (Pt).
* **Nudge the atomic positions of some of the atoms off their current position

These are not the only way, and there is no guarantee they can work for this current notebook. But we can try the first one or both of them


```python
import numpy as np

Ge_index = [atom.index for atom in Bulk_Ge if atom.symbol=="Ge"]

new_Bulk_Ge = Bulk_Ge.copy() # if you dont want to mutate the bulk_Ge atoms object above, you can copy it into a new atoms object for mutation purpose

new_Bulk_Ge.symbols[Ge_index[0:3]]="Pt" #we have just replace 3 Ge with Pt

print(new_Bulk_Ge)
```

    Atoms(symbols='Pt3Ge5', pbc=True, cell=[5.6574, 5.6574, 5.6574], spacegroup_kinds=...)
    

Now lets see how the symmetry has changed


```python
Ge_tuple = (new_Bulk_Ge.cell,new_Bulk_Ge.get_scaled_positions(),new_Bulk_Ge.get_atomic_numbers())

"""Now we can unpack the tuple into separate variables"""

(lattice,scaled_positions,numbers) = Ge_tuple #This might be useful later

"""lattice holds the three cell parameters, scaled_position holds the atomic coordinates and numbers hold the atomic number of the Ge atoms"""

symmetry_systems = get_symmetry_dataset(Ge_tuple,symprec=1e-5) 

"""The symprec keyword control how strict the symmetry search is. Too strict? or Too low? it might actual. You can experiment with various symprec to"""
"""see which one reports your parameters better"""

print(f"The spacegroup symbol of new_Bulk_Ge is {symmetry_systems.international}")

print(f"The wyckoffs symbols of new_Bulk_Ge is {symmetry_systems.wyckoffs}")

print(f"The hall symbol of new_Bulk_Ge is {symmetry_systems.hall}")

print(f"The hall number of new_Bulk_Ge is {symmetry_systems.hall_number}")

print(f"The spacegroup number of new_Bulk_Ge is {symmetry_systems.number}")
```

    The spacegroup symbol of new_Bulk_Ge is P-43m
    The wyckoffs symbols of new_Bulk_Ge is ['d', 'd', 'd', 'b', 'e', 'e', 'e', 'e']
    The hall symbol of new_Bulk_Ge is P -4 2 3
    The hall number of new_Bulk_Ge is 511
    The spacegroup number of new_Bulk_Ge is 215
    


```python
print(f"The space group has changed from {symmetry_packets.international} in the Bulk_Ge to {symmetry_systems.international} in the modified new_Bulk_Ge")
```

    The space group has changed from Fd-3m in the Bulk_Ge to P-43m in the modified new_Bulk_Ge
    

Here is what this result mean:

• Loss of Inversion (from Fd-3m to P-43m): Replacing 3 of the 4 face-centered atoms with Pt breaks the translational symmetry (go from F--> P) and removes the inversion center. This drops the space group from 227 to 215.

• Wyckoff changes (from 8b to --> 3d + 1b + 4e): Because the 8 sites are no longer the same as before, the single 8-fold wyckofs now splits into three different wyckoff sets that match the new Pt3Ge5 formula:
	

**can displacing the atomic position of some of the Ge atoms in the bulk_Ge achieve the same result?**


```python
displaced_Ge = Bulk_Ge.copy()

atomic_positions = displaced_Ge.positions

#print(atomic_positions)

#lets displace the Z position of Ge from their current position

disp_Ge_index = [atom.index for atom in displaced_Ge if atom.symbol=="Ge"][0:3]

displaced_Ge.positions[disp_Ge_index,2]+=0.03

print(displaced_Ge.positions)


```

    [[0.707175 0.707175 0.737175]
     [3.535875 0.707175 3.565875]
     [0.707175 3.535875 3.565875]
     [3.535875 3.535875 0.707175]
     [4.950225 2.121525 2.121525]
     [4.950225 4.950225 4.950225]
     [2.121525 2.121525 4.950225]
     [2.121525 4.950225 2.121525]]
    

Lets see if this is sufficient to break symmetry


```python
disp_tuple = (displaced_Ge.cell,displaced_Ge.get_scaled_positions(),displaced_Ge.get_atomic_numbers())

"""Now we can unpack the tuple into separate variables"""

(lattice,scaled_positions,numbers) = disp_tuple #This might be useful later

"""lattice holds the three cell parameters, scaled_position holds the atomic coordinates and numbers hold the atomic number of the Ge atoms"""

symmetry_disp = get_symmetry_dataset(disp_tuple,symprec=1e-5) 

"""The symprec keyword control how strict the symmetry search is. Too strict? or Too low? it might actual. You can experiment with various symprec to"""
"""see which one reports your parameters better"""

print(f"The spacegroup symbol of disp_Ge is {symmetry_disp.international}")

print(f"The wyckoffs symbols of disp_Ge is {symmetry_disp.wyckoffs}")

print(f"The hall symbol of disp_Ge is {symmetry_disp.hall}")

print(f"The hall number of disp_Ge is {symmetry_disp.hall_number}")

print(f"The spacegroup number of disp_Ge is {symmetry_disp.number}")
```

    The spacegroup symbol of disp_Ge is Cmm2
    The wyckoffs symbols of disp_Ge is ['b', 'c', 'c', 'a', 'd', 'e', 'e', 'd']
    The hall symbol of disp_Ge is C 2 -2
    The hall number of disp_Ge is 173
    The spacegroup number of disp_Ge is 35
    


```python

```
