import pandas as pd
from typing import Dict, List, Set, Tuple

# Monoisotopic masses of amino acid residues
AA_MASSES = {
    'A': 71.03711, 'R': 156.10111, 'N': 114.04293, 'D': 115.02694, 'C': 103.00919,
    'E': 129.04259, 'Q': 128.05858, 'G': 57.02146, 'H': 137.05891, 'I': 113.08406,
    'L': 113.08406, 'K': 128.09496, 'M': 131.04049, 'F': 147.06841, 'P': 97.05276,
    'S': 87.03203, 'T': 101.04768, 'W': 186.07931, 'Y': 163.06333, 'V': 99.06841,
    'U': 150.95363, 'O': 237.14772
}
H2O_MASS = 18.010565

def calculate_mass(sequence: str) -> float:
    """Calculates the monoisotopic mass of a peptide sequence."""
    mass = H2O_MASS
    for aa in sequence:
        mass += AA_MASSES.get(aa, 0.0)
    return mass

def count_missed_cleavages(sequence: str) -> int:
    """
    Counts missed cleavages (internal K or R).
    Does not count K or R at the very end of the sequence.
    """
    if not sequence:
        return 0
    
    internal_seq = sequence[:-1]
    return internal_seq.count('K') + internal_seq.count('R')

def digest_sequence_fragments(sequence: str) -> List[str]:
    """
    Splits a sequence into fragments based on Trypsin rules (after K or R).
    Returns basic fragments (0 missed cleavages).
    """
    fragments = []
    current_fragment = ""
    for char in sequence:
        current_fragment += char
        if char in ['K', 'R']:
            fragments.append(current_fragment)
            current_fragment = ""
    if current_fragment:
        fragments.append(current_fragment)
    return fragments

def generate_peptides(sequence: str, max_missed_cleavages: int) -> Set[str]:
    """
    Generates all peptides for a given sequence and missed cleavage allowance.
    Returns a set of unique peptide sequences.
    """
    fragments = digest_sequence_fragments(sequence)
    
    peptides = set()
    n = len(fragments)
    
    if max_missed_cleavages >= 0:
        for f in fragments:
            if f: peptides.add(f)
            
    if max_missed_cleavages >= 1:
        for i in range(n - 1):
            p = fragments[i] + fragments[i+1]
            if p: peptides.add(p)
            
    if max_missed_cleavages >= 2:
        for i in range(n - 2):
            p = fragments[i] + fragments[i+1] + fragments[i+2]
            if p: peptides.add(p)
            
    return peptides

def parse_fasta(content: str) -> Dict[str, str]:
    """Parses fasta content into a dict of header -> sequence."""
    proteins = {}
    current_header = None
    current_lines = []
    
    for line in content.splitlines():
        line = line.strip()
        if not line: continue
        if line.startswith(">"):
            if current_header:
                proteins[current_header] = "".join(current_lines)
            current_header = line[1:].split()[0]
            current_lines = []
        else:
            current_lines.append(line)
            
    if current_header:
        proteins[current_header] = "".join(current_lines)
        
    return proteins

def processing_pipeline(fasta_content: str, max_missed_cleavages: int) -> pd.DataFrame:
    """
    Full pipeline: Parse -> Digest -> Process -> DataFrame
    """
    proteins = parse_fasta(fasta_content)
    
    peptide_map: Dict[str, Set[str]] = {}
    
    for prot_id, seq in proteins.items():
        peptides = generate_peptides(seq, max_missed_cleavages)
        for pep in peptides:
            if pep not in peptide_map:
                peptide_map[pep] = set()
            peptide_map[pep].add(prot_id)
            
    data_rows = []
    for pep, prot_ids in peptide_map.items():
        mass = calculate_mass(pep)
        length = len(pep)
        missed = count_missed_cleavages(pep)
        prot_list = sorted(list(prot_ids))
        prot_str = ";".join(prot_list)
        is_proteotypic = "Proteotypic" if len(prot_ids) == 1 else "Shared"
        
        data_rows.append({
            "peptide_sequence": pep,
            "protein_id": prot_str,
            "proteotypicity": is_proteotypic,
            "missed_cleavages": missed,
            "length": length,
            "monoisotopic_mass": mass
        })
        
    df = pd.DataFrame(data_rows)
    return df
