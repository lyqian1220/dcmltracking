import os, sys, json
from pathlib import Path

here = Path(__file__).parent

class Particle:
    def __init__(self, name: str, mother=None, children=None, id: int=0):
        
        # Decay chain variables
        self.name = name
        self.mother = mother
        self.children = children if children is not None else []
        self.id = id
        
        # PDG variables
        is_find = self.get_particle_by_name(name)
        if not is_find:
            raise ValueError(f"Particle {name} not found in database")


    def load_database(self) -> json:
        # Load particle database
        with open(os.path.join(os.path.dirname(__file__), f"{here}/particle_bes3.json"), "r") as f:
            particle_database = json.load(f)
        return particle_database
        
    def get_particle_by_name(self, name: str) -> bool:
        dt = self.load_database()

        if name in dt.keys():
            self.mass = dt[name]['mass'] / 1000 # MeV/c^2 -> GeV/c^2
            self.mass_err = dt[name]['mass_error'] / 1000
            self.width = dt[name]['width'] / 1000 # MeV -> GeV
            self.width_err = dt[name]['width_error'] / 1000
            self.long_lifetime = dt[name]['long_lifetime'] # bool

            self.mcid = dt[name]['mcid']
            self.charge = dt[name]['charge']
            self.quantum_C = dt[name]['quantum_C']
            self.quantum_G = dt[name]['quantum_G']
            self.quantum_I = dt[name]['quantum_I']
            self.quantum_J = dt[name]['quantum_J']
            self.quantum_P = dt[name]['quantum_P']

            self.programmatic_name = dt[name]['programmatic_name']
            self.latex_name = dt[name]['latex_name']
            self.evtgen_name = dt[name]['evtgen_name']

            return True
        else:
            return False


if __name__ == "__main__":
    # aaa = Particle("J/psi")
    # print(aaa.name)

    a = Particle("e+")
    print(a.mass)

    a = Particle("mu+")
    print(a.mass)

    a = Particle("pi+")
    print(a.mass)

    a = Particle("K+")
    print(a.mass)

    a = Particle("p+")
    print(a.mass)

    a = Particle("rho+")
    print(a.mass)

    a = Particle("eta'")
    print(a.evtgen_name)
