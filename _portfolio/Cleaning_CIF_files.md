---
title: "Verifying Published Crystal Structures in Python: A Hands-On ASE & Pymatgen Tutorial with Kanatzidisite"
excerpt: "Verifying crystal information from published literature"
date: 2026-12-20
---

Paper used : ***Bindi, L.; Zhou, X.; Deng, T.; Li, Z.; Wolverton, C. Kanatzidisite: A Natural Compound with Distinctive van der Waals Heterolayered Architecture. J. Am. Chem. Soc. 2023, 145 (33), 18227–18232. DOI: 10.1021/jacs.3c06433***

This tutorial use this paper cited above (link here: [kanatzidisite](https://doi.org/10.1021/jacs.3c06433)). And the CIF used in the tutorial was pulled from the CDC database having already been deposited there by the authors [link here](https://www.ccdc.cam.ac.uk/structures/search?pid=ccdc:2270579&issn=0002-7863&id=doi:10.1021/jacs.3c06433&sid=ACS). The deposition ID is 2270579. 

Since the CIF was derived experimentally from a single xray diffraction study, we will use ASE/Pymatgen/Spglib to retrieve the experimentally derived lattice parameters, bond lenghts, angles, spacegroup and other crystal information. Previous tutorials have examines how to classify a periodic crystal using the Spglib python package, and also convert between standard unit cell and primitive unit cell. link here [Symmetry_analysis_ASE/Spglib/Pymatgen](https://yfasasi.github.io/portfolio/conventional_to_primitive/). 

1. The first thing is to retrieve the crystal information from the CIF. The CIF has been downloaded from the referenced databse above. The CIF can be loaded using ASE `read` or pymatgen `Structure.from_file`. Then we can print out the lattice parameters to see if it matches those reported in the paper.


```python
from ase.io import read,write
import os,glob,shutil
import numpy as np

cif_file = []
for root,folders,files in os.walk("./"):
    for file in files:
        if "cif" in file and "227" in file: #trying to rename the file because it contain digits used in naming
            os.rename(os.path.join(os.getcwd(),file),os.path.join(os.getcwd(),"kanatsidizite.cif"))
            
atoms = read("./kanatsidizite.cif",format="cif")

print("-"*50)

print(f"{'Chemical Formula':<23} | {atoms.get_chemical_formula()}")

print(f"{'Unique Chemical Symbols':<23} | {np.unique(atoms.get_chemical_symbols())}")

print(f"{'Lattice parameters (a, b, c,\u03B1,\u03B2,\u03B3)':<23} | {atoms.cell.cellpar()}")
            
```

    --------------------------------------------------
    Chemical Formula        | Bi2S6Sb2Te2
    Unique Chemical Symbols | ['Bi' 'S' 'Sb' 'Te']
    Lattice parameters (a, b, c,α,β,γ) | [ 4.0021  3.9963 21.1009 90.     95.392  90.    ]
    

We can obtain other physical properties such as molar mass (u),density,volume and bond lenght as follow



```python
print("-"*50)

print("mass analysis")

print("-"*50)

print(f"The molar mass of kanatsidisite is:,{np.sum(atoms.get_masses())}")

print(f"The density of kanatsidisite mineral is:,{np.sum(atoms.get_masses()) / atoms.get_volume() * 1.66054} g/cm3") 

#ASE gives atomic mass unit / angstrom cub. so convert to g/cm3 

from spglib import get_symmetry_dataset

cell_tuple = (atoms.cell,atoms.get_scaled_positions(),atoms.get_atomic_numbers())

spg_checker = get_symmetry_dataset(cell_tuple,symprec=1e-5)
print("="*50)
print("spacegroup analysis")
print("-"*50)
print(f"The crystal system is: {atoms.cell.get_bravais_lattice().longname}")
print(f"The spacegroup symbol is: {spg_checker.international}")
print(f"The spacegroup number is: {spg_checker.number}")
print(f"The hall symbol is: {spg_checker.hall}")
print(f"The hall number is: {spg_checker.hall_number}")


```

    --------------------------------------------------
    mass analysis
    --------------------------------------------------
    The molar mass of kanatsidisite is:,1109.0408
    The density of kanatsidisite mineral is:,5.481202445325388 g/cm3
    ==================================================
    spacegroup analysis
    --------------------------------------------------
    The crystal system is: primitive monoclinic
    The spacegroup symbol is: P2_1/m
    The spacegroup number is: 11
    The hall symbol is: -P 2yb
    The hall number is: 60
    

#### Bond lenght analysis: The structure of kanatsidisite contain two BiSbS3 layer with a Te-Te square net at the middle making it a vdW layered material


```python
from ase.geometry.analysis import Analysis

ana = Analysis(atoms)

Bi_Te_distnace = atoms.get_distance([atom.index for atom in atoms if atom.symbol=="Bi"],
                                    [atom.index for atom in atoms if atom.symbol=="Te"],mic=True)

print(f"The bond lenght between Bi and Te in kanatsidisite is:{Bi_Te_distnace:.4f} \u00c5")

Bi_S_distance = atoms.get_distance([atom.index for atom in atoms if atom.symbol=="Bi"],
                                    [atom.index for atom in atoms if atom.symbol=="S"],mic=True)

print(f"The bond lenght between Bi and Te in kanatsidisite is:{Bi_S_distance:.4f} \u00c5")

```

    The bond lenght between Bi and Te in kanatsidisite is:3.3084 Å
    


    ---------------------------------------------------------------------------

    ValueError                                Traceback (most recent call last)

    Cell In[88], line 10
          6                                     [atom.index for atom in atoms if atom.symbol=="Te"],mic=True)
          7 
          8 print(f"The bond lenght between Bi and Te in kanatsidisite is:{Bi_Te_distnace:.4f} \u00c5")
          9 
    ---> 10 Bi_S_distance = atoms.get_distance([atom.index for atom in atoms if atom.symbol=="Bi"],
         11                                     [atom.index for atom in atoms if atom.symbol=="S"],mic=True)
         12 
         13 print(f"The bond lenght between Bi and Te in kanatsidisite is:{Bi_S_distance:.4f} \u00c5")
    

    File ~\AppData\Local\Python\pythoncore-3.15-64\Lib\site-packages\ase\atoms.py:1524, in _LimitedAtoms.get_distance(self, a0, a1, mic, vector)
       1518 def get_distance(self, a0, a1, mic=False, vector=False):
       1519     """Return distance between two atoms.
       1520 
       1521     Use mic=True to use the Minimum Image Convention.
       1522     vector=True gives the distance vector (from a0 to a1).
       1523     """
    -> 1524     return self.get_distances(a0, [a1], mic=mic, vector=vector)[0]
    

    File ~\AppData\Local\Python\pythoncore-3.15-64\Lib\site-packages\ase\atoms.py:1545, in _LimitedAtoms.get_distances(self, a, indices, mic, vector)
       1542     cell = self.cell
       1543     pbc = self.pbc
    -> 1545 D, D_len = get_distances(p1, p2, cell=cell, pbc=pbc)
       1547 if vector:
       1548     D.shape = (-1, 3)
    

    File ~\AppData\Local\Python\pythoncore-3.15-64\Lib\site-packages\ase\geometry\geometry.py:388, in get_distances(p1, p2, cell, pbc)
        386 else:
        387     p2 = np.atleast_2d(p2)
    --> 388     D = (p2[np.newaxis, :, :] - p1[:, np.newaxis, :]).reshape((-1, 3))
        390 (D, ), (D_len, ) = conditional_find_mic([D], cell=cell, pbc=pbc)
        392 if p2 is None:
    

    ValueError: operands could not be broadcast together with shapes (1,1,6,3) (1,1,2,3) 


>That likely failed because there are more than Bi-S bond in the structure. we can avoid this by taking only one Sulfur atom


```python
from ase.geometry.analysis import Analysis

ana = Analysis(atoms)

Bi_Te_distnace = atoms.get_distance([atom.index for atom in atoms if atom.symbol=="Bi"],
                                    [atom.index for atom in atoms if atom.symbol=="Te"],mic=True)

print(f"The bond lenght between Bi and Te in kanatsidisite is:{Bi_Te_distnace:.4f} \u00c5")

Bi_S_distance = atoms.get_distance([atom.index for atom in atoms if atom.symbol=="Bi"],
                                    [atom.index for atom in atoms if atom.symbol=="S"][0],mic=True)

print(f"The bond lenght between Bi and S in kanatsidisite is:{Bi_S_distance:.4f} \u00c5")
```

    The bond lenght between Bi and Te in kanatsidisite is:3.3084 Å
    The bond lenght between Bi and S in kanatsidisite is:6.2780 Å
    

The Bi-S bond distance is too high to be trusted. Real bonds arent that long. The indexing is probably picking a sulfur atoms thats not directly bonded to a Bismuth, but to some other atoms. using the plural `get_distances` is safe here to inspect all the atom-Sulfur bonds


```python
Bi_S_distances = atoms.get_distances([atom.index for atom in atoms if atom.symbol=="Bi"][0],
                                    [atom.index for atom in atoms if atom.symbol=="S"],mic=True)

print(Bi_S_distances)

import numpy as np

print("="*50)

print(f"Bi-S bond analysis")

print("-"*50)
print(f"The real bond distance between Bi and S are",np.sort(Bi_S_distances[Bi_S_distances<4.0]))

print(f"The minimum bond distance between Bi and S is", np.min(np.sort(Bi_S_distances[Bi_S_distances<4.0])))

print(f"The maximum bond distance between Bi and S is", np.max(np.sort(Bi_S_distances[Bi_S_distances<4.0])))

print("="*50)


```

    [6.27798426 8.75297926 3.00327451 9.7248475  7.58246214 2.72479113]
    ==================================================
    Bi-S bond analysis
    --------------------------------------------------
    The real bond distance between Bi and S are [2.72479113 3.00327451]
    The minimum bond distance between Bi and S is 2.72479113285962
    The maximum bond distance between Bi and S is 3.0032745059167967
    ==================================================
    

It seems there are three different non equivalent sulfur atoms. One sulfur is located in an enviroment bridging two metals (Sb and Bi). The Bi-S distance measuring up to 6.2,8.75,9.72 and 7.58 are not real bond distance. They are measuring Bi-S distance across different layers, not within. 


```python
Sb_S_bond_distance = atoms.get_distances([atom.index for atom in atoms if atom.symbol=="Sb"][0],
                                         [atom.index for atom in atoms if atom.symbol=="S"],mic=True)
print(Sb_S_bond_distance)

print("="*50)

print(f"The minimum bond distance between Sb and S is {np.min(Sb_S_bond_distance[Sb_S_bond_distance<4])}")

print(f"The maximum bond distance between Sb and S is {np.max(Sb_S_bond_distance[Sb_S_bond_distance<4])}")

print("-"*50)
```

    [ 5.12890592  3.01519762  7.76754349  2.90159674  2.88871046 10.29483399]
    ==================================================
    The minimum bond distance between Sb and S is 2.888710460086347
    The maximum bond distance between Sb and S is 3.0151976212103553
    --------------------------------------------------
    


```python
Te_Te_bond_lenght = ana.get_bonds("Te","Te")

#print(Te_Te_bond_lenght.get_values())

bond_lenght = ana.get_values(Te_Te_bond_lenght)

print(f"The Te-Te bond distance is {bond_lenght[0][0]}")
```

    The Te-Te bond distance is 2.578218185206965
    


```python
!jupyter nbconvert Cleaning_CIF_files.ipynb --to markdown
```

    This application is used to convert notebook files (*.ipynb) to various other
    formats.
    
    WARNING: THE COMMANDLINE INTERFACE MAY CHANGE IN FUTURE RELEASES.
    
    Options
    =======
    The options below are convenience aliases to configurable class-options,
    as listed in the "Equivalent to" description-line of the aliases.
    To see all configurable class-options for some <cmd>, use:
        <cmd> --help-all
    
    --debug
        set log level to logging.DEBUG (maximize logging output)
        Equivalent to: [--Application.log_level=10]
    --show-config
        Show the application's configuration (human-readable format)
        Equivalent to: [--Application.show_config=True]
    --show-config-json
        Show the application's configuration (json format)
        Equivalent to: [--Application.show_config_json=True]
    --generate-config
        generate default config file
        Equivalent to: [--JupyterApp.generate_config=True]
    -y
        Answer yes to any questions instead of prompting.
        Equivalent to: [--JupyterApp.answer_yes=True]
    --execute
        Execute the notebook prior to export.
        Equivalent to: [--ExecutePreprocessor.enabled=True]
    --allow-errors
        Continue notebook execution even if one of the cells throws an error and include the error message in the cell output (the default behaviour is to abort conversion). This flag is only relevant if '--execute' was specified, too.
        Equivalent to: [--ExecutePreprocessor.allow_errors=True]
    --stdin
        read a single notebook file from stdin. Write the resulting notebook with default basename 'notebook.*'
        Equivalent to: [--NbConvertApp.from_stdin=True]
    --stdout
        Write notebook output to stdout instead of files.
        Equivalent to: [--NbConvertApp.writer_class=StdoutWriter]
    --inplace
        Run nbconvert in place, overwriting the existing notebook (only
                relevant when converting to notebook format)
        Equivalent to: [--NbConvertApp.use_output_suffix=False --NbConvertApp.export_format=notebook --FilesWriter.build_directory=]
    --clear-output
        Clear output of current file and save in place,
                overwriting the existing notebook.
        Equivalent to: [--NbConvertApp.use_output_suffix=False --NbConvertApp.export_format=notebook --FilesWriter.build_directory= --ClearOutputPreprocessor.enabled=True]
    --coalesce-streams
        Coalesce consecutive stdout and stderr outputs into one stream (within each cell).
        Equivalent to: [--NbConvertApp.use_output_suffix=False --NbConvertApp.export_format=notebook --FilesWriter.build_directory= --CoalesceStreamsPreprocessor.enabled=True]
    --no-prompt
        Exclude input and output prompts from converted document.
        Equivalent to: [--TemplateExporter.exclude_input_prompt=True --TemplateExporter.exclude_output_prompt=True]
    --no-input
        Exclude input cells and output prompts from converted document.
                This mode is ideal for generating code-free reports.
        Equivalent to: [--TemplateExporter.exclude_output_prompt=True --TemplateExporter.exclude_input=True --TemplateExporter.exclude_input_prompt=True]
    --allow-chromium-download
        Whether to allow downloading chromium if no suitable version is found on the system.
        Equivalent to: [--WebPDFExporter.allow_chromium_download=True]
    --disable-chromium-sandbox
        Disable chromium security sandbox when converting to PDF..
        Equivalent to: [--WebPDFExporter.disable_sandbox=True]
    --show-input
        Shows code input. This flag is only useful for dejavu users.
        Equivalent to: [--TemplateExporter.exclude_input=False]
    --embed-images
        Embed the images as base64 dataurls in the output. This flag is only useful for the HTML/WebPDF/Slides exports.
        Equivalent to: [--HTMLExporter.embed_images=True]
    --sanitize-html
        Whether the HTML in Markdown cells and cell outputs should be sanitized..
        Equivalent to: [--HTMLExporter.sanitize_html=True]
    --log-level=<Enum>
        Set the log level by value or name.
        Choices: any of [0, 10, 20, 30, 40, 50, 'DEBUG', 'INFO', 'WARN', 'ERROR', 'CRITICAL']
        Default: 30
        Equivalent to: [--Application.log_level]
    --config=<Unicode>
        Full path of a config file.
        Default: ''
        Equivalent to: [--JupyterApp.config_file]
    --to=<Unicode>
        The export format to be used, either one of the built-in formats
        ['asciidoc', 'custom', 'html', 'latex', 'markdown', 'notebook', 'pdf',
        'python', 'qtpdf', 'qtpng', 'rst', 'script', 'slides', 'webpdf'] or a dotted
        object name that represents the import path for an ``Exporter`` class
        Default: ''
        Equivalent to: [--NbConvertApp.export_format]
    --template=<Unicode>
        Name of the template to use
        Default: ''
        Equivalent to: [--TemplateExporter.template_name]
    --template-file=<Unicode>
        Name of the template file to use
        Default: None
        Equivalent to: [--TemplateExporter.template_file]
    --theme=<Unicode>
        Template specific theme(e.g. the name of a JupyterLab CSS theme distributed
        as prebuilt extension for the lab template)
        Default: 'light'
        Equivalent to: [--HTMLExporter.theme]
    --sanitize_html=<Bool>
        Whether the HTML in Markdown cells and cell outputs should be sanitized.This
        should be set to True by nbviewer or similar tools.
        Default: False
        Equivalent to: [--HTMLExporter.sanitize_html]
    --writer=<DottedObjectName>
        Writer class used to write the results of the conversion
        Default: 'FilesWriter'
        Equivalent to: [--NbConvertApp.writer_class]
    --post=<DottedOrNone>
        PostProcessor class used to write the results of the conversion
        Default: ''
        Equivalent to: [--NbConvertApp.postprocessor_class]
    --output=<Unicode>
        Overwrite base name use for output files. Supports pattern replacements
        '{notebook_name}'.
        Default: '{notebook_name}'
        Equivalent to: [--NbConvertApp.output_base]
    --output-dir=<Unicode>
        Directory to write output(s) to. Defaults to output to the directory of each
        notebook. To recover previous default behaviour (outputting to the current
        working directory) use . as the flag value.
        Default: ''
        Equivalent to: [--FilesWriter.build_directory]
    --reveal-prefix=<Unicode>
        The URL prefix for reveal.js (version 3.x). This defaults to the reveal CDN,
        but can be any url pointing to a copy of reveal.js.
    
        For speaker notes to work, this must be a relative path to a local copy of
        reveal.js: e.g., "reveal.js".
    
        If a relative path is given, it must be a subdirectory of the current
        directory (from which the server is run).
    
        See the usage documentation
        (https://nbconvert.readthedocs.io/en/latest/usage.html#reveal-js-html-
        slideshow) for more details.
        Default: ''
        Equivalent to: [--SlidesExporter.reveal_url_prefix]
    --nbformat=<Enum>
        The nbformat version to write. Use this to downgrade notebooks.
        Choices: any of [1, 2, 3, 4]
        Default: 4
        Equivalent to: [--NotebookExporter.nbformat_version]
    
    Examples
    --------
    
        The simplest way to use nbconvert is
    
                > jupyter nbconvert mynotebook.ipynb --to html
    
                Options include ['asciidoc', 'custom', 'html', 'latex', 'markdown', 'notebook', 'pdf', 'python', 'qtpdf', 'qtpng', 'rst', 'script', 'slides', 'webpdf'].
    
                > jupyter nbconvert --to latex mynotebook.ipynb
    
                Both HTML and LaTeX support multiple output templates. LaTeX includes
                'base', 'article' and 'report'.  HTML includes 'basic', 'lab' and
                'classic'. You can specify the flavor of the format used.
    
                > jupyter nbconvert --to html --template lab mynotebook.ipynb
    
                You can also pipe the output to stdout, rather than a file
    
                > jupyter nbconvert mynotebook.ipynb --stdout
    
                PDF is generated via latex
    
                > jupyter nbconvert mynotebook.ipynb --to pdf
    
                You can get (and serve) a Reveal.js-powered slideshow
    
                > jupyter nbconvert myslides.ipynb --to slides --post serve
    
                Multiple notebooks can be given at the command line in a couple of
                different ways:
    
                > jupyter nbconvert notebook*.ipynb
                > jupyter nbconvert notebook1.ipynb notebook2.ipynb
    
                or you can specify the notebooks list in a config file, containing::
    
                    c.NbConvertApp.notebooks = ["my_notebook.ipynb"]
    
                > jupyter nbconvert --config mycfg.py
    
    To see all available configurables, use `--help-all`.
    
    

    [NbConvertApp] WARNING | pattern 'Cleaning_CIF_files.ipynb' matched no files
    


```python

```
