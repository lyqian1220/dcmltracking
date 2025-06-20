import logging, sys
import numpy as np
from pathlib import Path

here = Path(__file__).parent.parent
sys.path.append(str(here))
from version import __version__, __discription__
print(f"Using pyBes3TrkValid version {__version__} ({__discription__}) ... ")

logger = logging.getLogger(__name__)
logger.setLevel(logging.DEBUG)

class McParticle():
    """
    A class to represent a Monte Carlo particle.
    Args:
        particle_id (int): The MC Particle ID
        p (np.ndarray): The Particle momentum
        pdg (int): The PDG code
    """
    
    def __init__(
        self,
        particle_id: int,
        p: np.ndarray,
        pdg: int,
        **kwargs
    ):        
        self.particle_id = particle_id
        self.p = p
        self.pdg = pdg
        
    def print(self):
        return f"McParticle(particle_id={self.particle_id}, p={self.p}, pdg={self.pdg})"
    
    
if __name__ == "__main__":
    a = McParticle(1, np.array([1, 2, 3]), 11)
    print(a.print())