"""utility functions for MCS clustering"""

from multiprocessing import Pool
from functools import partial
#rdkit 
from rdkit import Chem, Geometry
from rdkit.Chem import AllChem
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator

def mapper(n_jobs):
    '''
    Function for parallel computing:
    Original Implementation: https://github.com/molecularsets/moses/blob/master/moses/utils.py
    Returns function for map call.
    If n_jobs == 1, will use standard map
    If n_jobs > 1, will use multiprocessing pool
    If n_jobs is a pool object, will return its map function
    '''
    if n_jobs == 1:
        def _mapper(*args, **kwargs):
            return list(map(*args, **kwargs))
 
        return _mapper
    elif isinstance(n_jobs, int):
        pool = Pool(n_jobs)
 
        def _mapper(*args, **kwargs):
            try:
                result = pool.map(*args, **kwargs)
            finally:
                pool.terminate()
            return result
 
        return _mapper
    else:
        return n_jobs.map
    
def compute_morgan2(smi):
    """
    parallel converting SMILES to RDkit Mols
    """
    mol = Chem.MolFromSmiles(smi)
    fp = AllChem.GetMorganFingerprintAsBitVect(mol,3)
    return fp

def collect_fps(smi_list, n_jobs=8):
    """
    parallel converting SMILES to ECFP6 1024 bits
    """    
    generator = GetMorganGenerator(radius=2, fpSize=2048)
    fps = [generator.GetFingerprint(mol) for mol in smi2mol(smi_list, n_jobs=n_jobs)]
    return fps

def s2m(smi):
    return Chem.MolFromSmiles(smi)

def smi2mol(smi_list,n_jobs=1):
    """
    parallel converting SMILES to rdkit mols
    """
    mols =  mapper(n_jobs)(
        partial(s2m), smi_list
    )
    return mols


def smiles_to_aligned_mols(smiles, core):
    """
    Convert SMILES to RDKit Mol objects with 2D coordinates aligned to a core.

    Parameters
    ----------
    smiles : list of str
        SMILES strings to convert.
    core : rdkit.Chem.Mol
        Core molecule to align against.

    Returns
    -------
    list of rdkit.Chem.Mol
        Mol objects with aligned 2D coordinates.
    """
    mols = [Chem.MolFromSmiles(s) for s in smiles]
    matching = [mol.GetSubstructMatch(core) for mol in mols]

    # generate coords for the core
    mol, match = mols[0], matching[0]
    AllChem.Compute2DCoords(mol)
    coords = [mol.GetConformer().GetAtomPosition(x) for x in match]
    coords_2d = [Geometry.Point2D(pt.x, pt.y) for pt in coords]
    for mol, match in zip(mols, matching):
        coord_dict = {match[i]: coord for i, coord in enumerate(coords_2d)}
        AllChem.Compute2DCoords(mol, coordMap=coord_dict)
    return mols