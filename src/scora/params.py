"""Parameter object for MCS extraction settings."""

from dataclasses import dataclass, replace

# The modes RDKit's rdFMCS accepts, via the lookup tables in mcs.py.
ATOM_MODES = ('any', 'exact')
BOND_MODES = ('any', 'exact')


@dataclass(frozen=True)
class MCSParams:
    """MCS settings that travel together through the clustering call chain.

    These seven values were previously passed individually through
    clustering() -> DetermineRelevantMCS() -> MCSFromMollist(), and again
    through the hybrid method's traverse_tree_hybrid() -> recluster_large_leaf()
    recursion. Bundling them removes that duplication.

    Frozen because the object is threaded through recursive calls, where a
    mutation part-way down would be very hard to trace. Use replace() to
    derive a variant.

    :param atom: Atom comparison mode - 'any' or 'exact'
    :param bond: Bond comparison mode - 'any' or 'exact'
    :param ring_matches_ring_only: Require ring atoms to match ring atoms
    :param complete_rings_only: Require complete ring matches
    :param core_mol_ratio: Minimum core-to-molecule heavy atom ratio
    :param population: Minimum fraction of molecules meeting core_mol_ratio
    :param validate_ring_consistency: Reject MCS with partial fused rings
    """

    atom: str = 'any'
    bond: str = 'any'
    ring_matches_ring_only: bool = True
    complete_rings_only: bool = False
    core_mol_ratio: float = 0.5
    population: float = 0.8
    validate_ring_consistency: bool = True

    def __post_init__(self):
        # core_mol_ratio and population are both floats in roughly the same
        # range, so passing them in the wrong order raises nothing and quietly
        # changes which chemical series are found. Range checks catch the cases
        # where a swapped or mistyped value falls outside its valid interval.
        if not 0 < self.core_mol_ratio <= 1:
            raise ValueError(
                f'core_mol_ratio must be in (0, 1], got {self.core_mol_ratio}')
        if not 0 < self.population <= 1:
            raise ValueError(
                f'population must be in (0, 1], got {self.population}')
        if self.atom not in ATOM_MODES:
            raise ValueError(f'atom must be one of {ATOM_MODES}, got {self.atom!r}')
        if self.bond not in BOND_MODES:
            raise ValueError(f'bond must be one of {BOND_MODES}, got {self.bond!r}')

    def replace(self, **changes):
        """Return a new MCSParams with the given fields changed."""
        return replace(self, **changes)
