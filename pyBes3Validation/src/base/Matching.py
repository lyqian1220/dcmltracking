import logging, sys
import numpy as np
from pathlib import Path

here = Path(__file__).parent.parent
sys.path.append(str(here))
from version import __version__, __discription__
print(f"Using pyBes3TrkValid version {__version__} ({__discription__}) ... ")

from RecTrack import RecTrack
from McParticle import McParticle

logger = logging.getLogger(__name__)
logger.setLevel(logging.DEBUG)

class Matching():
    """
    A class to represent a matching between a reconstructed track and a Monte Carlo particle.
    """
    
    def __init__(
        self,
        **kwargs
    ):        
        pass
        
        
    def count_shared_hits(self, rec_track, mc_particle):
        """
        Count the number of shared hits between a reconstructed track and a Monte Carlo particle.
        Args:
            rec_track (RecTrack): The reconstructed track
            mc_particle (McParticle): The Monte Carlo particle
        Returns:
            n_shared_hits (int): The number of shared hits
        """
        
        n_shared_hits = 0
        return n_shared_hits
    
    
    def matched_angle(self, rec_track, mc_particle):
        """
        Calculate the angle between a reconstructed track and a Monte Carlo particle.
        Args:
            rec_track (RecTrack): The reconstructed track
            mc_particle (McParticle): The Monte Carlo particle
        Returns:
            angle (float): The angle between the two particles
        """
        
        angle = 0
        return angle
    
    
    def matched_momentum(self, rec_track, mc_particle):
        """
        Calculate the momentum difference between a reconstructed track and a Monte Carlo particle.
        Args:
            rec_track (RecTrack): The reconstructed track
            mc_particle (McParticle): The Monte Carlo particle
        Returns:
            momentum (float): The momentum difference between the two particles
        """
        
        momentum = 0
        return momentum
    
    
    def check_clone(self, rec_track, mc_particle):
        """
        Check if a reconstructed track is a clone of a Monte Carlo particle.
        Args:
            rec_track (RecTrack): The reconstructed track
            mc_particle (McParticle): The Monte Carlo particle
        Returns:
            isClone (bool): True if the track is a clone, False otherwise
        """
        
        isClone = False
        return isClone
    
    
    def check_fake(self, rec_track, mc_particle):
        """
        Check if a reconstructed track is fake.
        Args:
            rec_track (RecTrack): The reconstructed track
            mc_particle (McParticle): The Monte Carlo particle
        Returns:
            isFake (bool): True if the track is fake, False otherwise
        """
        
        isFake = False
        return isFake
    
    
    def check_ghost(self, rec_track, mc_particle):
        """
        Check if a reconstructed track is a ghost.
        Args:
            rec_track (RecTrack): The reconstructed track
            mc_particle (McParticle): The Monte Carlo particle
        Returns:
            isGhost (bool): True if the track is a ghost, False otherwise
        """
        
        isGhost = False
        return isGhost

    
    
if __name__ == "__main__":
    track = RecTrack(1, 1, np.array([1, 2, 3]), np.array([0.1, 0.2, 0.3]))
    particle = McParticle(1, np.array([1, 2, 3]), 11)
    matching = Matching()
    
    num_shared_hits = matching.count_shared_hits(track, particle)
    print("Number of shared hits:", num_shared_hits)
    
    angle = matching.matched_angle(track, particle)
    print("Angle between particles:", angle)
    
    momentum = matching.matched_momentum(track, particle)
    print("Momentum difference:", momentum)
    
    isClone = matching.check_clone(track, particle)
    print("Is clone:", isClone)
    
    isFake = matching.check_fake(track, particle)
    print("Is fake:", isFake)
    
    isGhost = matching.check_ghost(track, particle)
    print("Is ghost:", isGhost)
