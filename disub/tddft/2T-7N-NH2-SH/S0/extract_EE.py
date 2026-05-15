import re

def extract_excitation_energies(filename):
    triplet_energy = None
    singlet_energy = None
    
    with open(filename, 'r') as file:
        content = file.read()

    # Find the TDDFT/TDA Excitation Energies section
    section_match = re.search(r'TDDFT/TDA Excitation Energies.*?(?=\n\n\n)', content, re.DOTALL | re.MULTILINE)
    
    if section_match:
        section = section_match.group(0)
        #print(section)
        
        # Extract energies
        excited_states = re.findall(r'Excited state\s+\d+:\s+excitation energy \(eV\)\s*=\s*(\d+\.\d+).*?Multiplicity:\s*(\w+)', section, re.DOTALL)
        
        for energy, multiplicity in excited_states:
            if multiplicity == 'Triplet' and triplet_energy is None:
                triplet_energy = float(energy)
            elif multiplicity == 'Singlet' and singlet_energy is None:
                singlet_energy = float(energy)
            
            if triplet_energy is not None and singlet_energy is not None:
                break

    return triplet_energy, singlet_energy

# Usage


def main():

    filename = 'test.out'  # Replace with your Q-Chem output file name
    triplet_energy, singlet_energy = extract_excitation_energies(filename)
    
    if triplet_energy is not None:
        print(triplet_energy)
    else:
        print("First Triplet Excitation Energy not found")
    
    if singlet_energy is not None:
        print(singlet_energy)
    else:
        print("First Singlet Excitation Energy not found")

if __name__ == "__main__":
    main()  # pragma: no cover
