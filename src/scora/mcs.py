"""functions for MCS clustering"""

#util functions
from .utils import collect_fps, smi2mol
from .params import MCSParams

import pandas as pd
import numpy as np
from sklearn.cluster import AgglomerativeClustering
#rdkit
from rdkit import Chem
from rdkit.Chem import rdFMCS
from rdkit.Chem import DataStructs

def calc_dist_matrix(smi_list, n_jobs=8):
    """
    Computes the pairwise Tanimoto distancs of the provided list of smiles (fingerprints) against itself.
    :params smi_list: a list of smiles strings
    :params n_jobs: number of cpu cores for parallel computing
    
    Returns:
        Symmetric matrix of Tanimoto distancs. Diagonal is set to zero.
    """
    # calculates the distance matrix between all paris of molecules, standard: Tanimoto and Morgan2 FPs
    fps = collect_fps(smi_list, n_jobs=n_jobs)
    nfps = len(fps)
    distances = np.zeros((nfps, nfps))

    for i in range(1, nfps):
        #set returnDistance=True to compute the distance (1-similarity)
        dist = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i], returnDistance=True)
        distances[i, :i] = dist
        distances[:i, i] = dist
    return distances 

def calc_size_and_assignment(children,n_data):
    """
    :params childen: the cluster.children_ from AgglomerativeClustering (https://scikit-learn.org/stable/modules/generated/sklearn.cluster.AgglomerativeClustering.html); array-like of shape (n_samples-1, 2)
    :params n_data: number of smiles
    
    :return 
    :num_mol_list: number of nodes (non-leaf + leaf nodes) in the hierarchical clustering
    :mol_dict: ids of mols under the nodes {node id: [mol ids]}
    """
    # Assigns molecules to the clusters of the UPGMA tree
    num_mol_list=[]
    mol_dict={}
    for i in range(len(children)):
        N=0
        mols_assigned=[]
        for j in range(len(children[i])):
            if children[i][j]<n_data:
                N+=1
                mols_assigned.append(children[i][j])
            else:
                N+=num_mol_list[children[i][j]-n_data]
                mols_assigned+=mol_dict[children[i][j]]
        num_mol_list.append(N)
        mol_dict[i+n_data]=mols_assigned
    return num_mol_list, mol_dict


def get_complete_fused_system_size(mol, matched_atoms, ring_info):
    """
    Find the size of the complete fused ring system that matched atoms belong to.

    Fixed to handle cases where matched atoms are adjacent to (but don't include)
    the spiro/fusion atom itself.

    :param mol: RDKit Mol object
    :param matched_atoms: Tuple of atom indices matched by MCS
    :param ring_info: RingInfo object from mol.GetRingInfo()
    :return: Number of atoms in the complete fused ring system
    """
    matched_set = set(matched_atoms)

    # Find all spiro/fusion atoms that are:
    # (a) in matched_atoms, OR
    # (b) neighbors of matched_atoms
    spiro_atoms = set()
    for idx in matched_atoms:
        atom = mol.GetAtomWithIdx(idx)
        # Check if matched atom is spiro/fusion
        if ring_info.NumAtomRings(idx) > 1:
            spiro_atoms.add(idx)
        # Check neighbors for spiro/fusion atoms
        for neighbor in atom.GetNeighbors():
            neighbor_idx = neighbor.GetIdx()
            if ring_info.NumAtomRings(neighbor_idx) > 1:
                spiro_atoms.add(neighbor_idx)

    if not spiro_atoms:
        return len(matched_atoms)  # No spiro/fused atoms involved

    # Get ALL rings containing any spiro atom OR any matched atom
    complete_system = set()
    for ring in ring_info.AtomRings():
        ring_set = set(ring)
        if ring_set & (spiro_atoms | matched_set):
            complete_system.update(ring_set)

    return len(complete_system)


def _find_spiro_atoms(mol, match, ring_info):
    """Collect spiro/fusion atoms in the match and among their neighbours.

    :param mol: RDKit Mol object
    :param match: Atom indices matched by the MCS
    :param ring_info: RingInfo from mol.GetRingInfo()
    :return: Set of atom indices that belong to more than one ring
    """
    spiro_atoms = set()
    for idx in match:
        atom = mol.GetAtomWithIdx(idx)
        # Check if matched atom is spiro/fusion
        if ring_info.NumAtomRings(idx) > 1:
            spiro_atoms.add(idx)
        # Check neighbors for spiro/fusion atoms
        for neighbor in atom.GetNeighbors():
            neighbor_idx = neighbor.GetIdx()
            if ring_info.NumAtomRings(neighbor_idx) > 1:
                spiro_atoms.add(neighbor_idx)
    return spiro_atoms


def _has_partial_ring(ring_info, spiro_atoms, match_set):
    """Report whether any ring holding a spiro atom is only partly matched.

    :param ring_info: RingInfo from mol.GetRingInfo()
    :param spiro_atoms: Spiro/fusion atom indices to check
    :param match_set: Set of atom indices matched by the MCS
    :return: True if a ring is partially captured, which must be rejected
    """
    for ring in ring_info.AtomRings():
        ring_set = set(ring)
        if not (ring_set & spiro_atoms):
            continue
        # Check if this ring is partially captured
        ring_in_match = ring_set & match_set
        if ring_in_match and ring_in_match != ring_set:
            return True
    return False


def validate_mcs_ring_consistency(mollist, mcs_smarts):
    """
    Validate that MCS doesn't represent partial fused ring systems.

    Returns False if:
    1. MCS atoms have inconsistent ring fusion across molecules, OR
    2. MCS captures only part of a fused/spiro ring system (not complete rings)

    :param mollist: List of RDKit Mol objects
    :param mcs_smarts: SMARTS string from FindMCS
    :return: True if valid, False if should reject
    """
    mcs_mol = Chem.MolFromSmarts(mcs_smarts)
    if mcs_mol is None:
        return True  # Can't validate, let it pass

    fusion_signatures = []

    for mol in mollist:
        # Find which atoms in the molecule match the MCS
        match = mol.GetSubstructMatch(mcs_mol)
        if not match:
            continue  # Skip if no match (shouldn't happen)

        ring_info = mol.GetRingInfo()
        spiro_atoms = _find_spiro_atoms(mol, match, ring_info)

        # MCS involves spiro/fused atoms - verify ALL rings containing spiro atoms
        # are COMPLETELY captured in the match
        if spiro_atoms and _has_partial_ring(ring_info, spiro_atoms, set(match)):
            return False  # Partial ring capture - REJECT

        fusion_signatures.append(bool(spiro_atoms))

    # Check for inconsistency: some molecules have fused rings in MCS, others don't
    if any(fusion_signatures) and not all(fusion_signatures):
        return False  # Inconsistent fusion - reject

    return True  # All checks passed


def mcs_from_mollist(mollist, params=None):
    '''
    functions for find the chemical series definition.
    :params: mollist: a list of RDkit Mols
    :params params: MCSParams with the MCS settings. Defaults to
        MCSParams(bond='exact', complete_rings_only=True, population=1), which
        are this function's historical defaults.
    '''
    if params is None:
        params = MCSParams(bond='exact', complete_rings_only=True, population=1)

    atom_match = {'any': rdFMCS.AtomCompare.CompareAny,
                 'exact': rdFMCS.AtomCompare.CompareElements}
    bond_match = {'any': rdFMCS.BondCompare.CompareAny,
                 'exact': rdFMCS.BondCompare.CompareOrderExact}

    mcs_smarts = rdFMCS.FindMCS(mollist, atomCompare=atom_match[params.atom],
                                bondCompare=bond_match[params.bond],
                                ringMatchesRingOnly=params.ring_matches_ring_only,
                                completeRingsOnly=params.complete_rings_only,
                                ringCompare=Chem.rdFMCS.RingCompare.StrictRingFusion,
                                timeout=1).smartsString

    # Validate ring consistency if enabled
    if params.validate_ring_consistency and not validate_mcs_ring_consistency(mollist, mcs_smarts):
        return None  # Reject partial/inconsistent fused rings

    #get the the number of heavy atom of the Core (mcs_smarts)
    mcs_mol = Chem.MolFromSmarts(mcs_smarts)
    #the assumption here is that the core should at least half the size (core_mol_ratio=0.5) of a molecule, (or structure-core raito <= 2)
    max_mol_atoms = mcs_mol.GetNumAtoms() / params.core_mol_ratio
    #check how many molecules fit the core-structure ratio>core_mol_ratio (default = 0.5)
    num_fitting_mols = sum(m.GetNumHeavyAtoms() <= max_mol_atoms for m in mollist)

    if num_fitting_mols / len(mollist) >= params.population:
        return mcs_smarts
    return None


def determine_relevant_mcs(n_data, children, mol_dict, moldata, min_cluster_size=5,
                           max_cluster_size=float('inf'), subseries=False, params=None):
    """
    filter out irrelevant clusters and calculate MCS on selected clusters

    :params n_data: number of smiles/mols
    :params children: the cluster.children_ from AgglomerativeClustering
    :params mol_dict: dictionary of {node id: [mol ids]}
    :params min_cluster_size: min size of the cluster
    :params subseries: if include any sub-series of a identified series
    :params params: MCSParams, see mcs_from_mollist()
    """
    if params is None:
        params = MCSParams(population=1)

    def visit(c):
        """Examine one node.

        :return: True to keep searching down this branch, False to stop.
        """
        # Leaf nodes hold a single molecule, so there is no MCS to find.
        if c < n_data:
            return False

        num_mols = len(mol_dict[c])
        if num_mols < min_cluster_size:  # not enough mols under the node
            return False
        if num_mols > max_cluster_size:  # too many to find a single core, search down
            return True

        mols_under_node = [moldata[i] for i in mol_dict[c]]
        smarts = mcs_from_mollist(mols_under_node, params)
        if not smarts:  # if not find a core, keep searching dwon.
            return True

        # keep the mcs and stop moving futher downward alog this branch...
        mcs_dict[c] = smarts
        return subseries  #keep searching down for finding all sub-series

    currlayer=[n_data*2-2] #https://scikit-learn.org/stable/modules/generated/sklearn.cluster.AgglomerativeClustering.html
    mcs_dict={}
    while len(currlayer)>0:
        childlayer=[]
        for c in currlayer:
            if visit(c):
                childlayer += children[c-n_data].tolist()

        currlayer=childlayer
    return mcs_dict

def calc_intra_dist(children,distdata,num_mol_list):
    # Calculates intra-cluster distance scores
    n_init=len(distdata)
    singletons=[1]*n_init
    num_mol_list=singletons+num_mol_list
    dist_up=np.zeros((n_init*2-1,n_init*2-1))
    dist_up[0:n_init,0:n_init]=distdata
    score_dict={}
    for i in range(len(children)):
        c1=children[i][0]
        c2=children[i][1]
        N1=num_mol_list[c1]
        N2=num_mol_list[c2]
        score_dict[i+n_init]=dist_up[c1,c2]
        update_x=np.zeros((1,n_init+i))
        for k in range(n_init+i):
            if k in [c1,c2]:
                dist_k=0
            else: 
                dist_k=(dist_up[c1,k]*N1+dist_up[c2,k]*N2)/(N1+N2)
            update_x[0,k]=dist_k
        dist_up[n_init+i,0:n_init+i]=update_x[0,:]
        dist_up[0:n_init+i,n_init+i]=update_x[0,:]
        
    return score_dict

def clustering(smi_list, min_cluster_size=5, max_cluster_size=float('inf'), subseries=False,
               calc_intra_distance=False, params=None, n_jobs=8):
    """
    main function to identify chemical series from a list of smiles.

    :params params: MCSParams with the MCS settings. Defaults to MCSParams().
    """
    if params is None:
        params = MCSParams()

    # number of mols
    n_data = len(smi_list)

    #mols
    mols = smi2mol(smi_list,n_jobs=n_jobs)

    # compute distance matrix
    dist_matrix = calc_dist_matrix(smi_list, n_jobs=n_jobs)

    # Apply UPGMA clustering
    cluster=AgglomerativeClustering(n_clusters=2, compute_full_tree=True, metric='precomputed',linkage='average')
    cluster.fit(dist_matrix)

    # Assign Clusters
    num_mol_list, mol_dict= calc_size_and_assignment(cluster.children_,n_data)

    # filter out irrelevant clusters and calculate MCS on selected clusters
    mcs_dict = determine_relevant_mcs(n_data, cluster.children_, mol_dict, mols,
                                     min_cluster_size, max_cluster_size, subseries, params)

    # build the series dataframe
    smarts = []
    node_ids = []
    for k,v in mcs_dict.items():
        node_ids.append(k)
        smarts.append(v)
    
    series_df = pd.DataFrame({'mcs_cluster_id': range(len(smarts)), 'Node_id':node_ids, 'SMARTS': smarts})
    
    if calc_intra_distance:
        intra_dist_dict = calc_intra_dist(cluster.children_, dist_matrix, num_mol_list)
        intra_dist = [intra_dist_dict[i] for i in node_ids]
        series_df['IntraClusterDist'] = intra_dist
    
    return series_df, cluster, dist_matrix
    