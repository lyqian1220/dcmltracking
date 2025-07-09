import logging, sys
import numpy as np
from pathlib import Path

here = Path(__file__).parent.parent
sys.path.append(str(here))
from version import __version__, __discription__
print(f"Using pyBes3TrkValid version {__version__} ({__discription__}) ... ")

logger = logging.getLogger(__name__)
logger.setLevel(logging.DEBUG)

class RecTrack():
    """
    A class to represent a reconstructed track.
    Args:
        track_id (int): The track ID
        track_type (int): The track type
        p (np.ndarray): The track momentum
        p_err (np.ndarray): The track momentum error
    """
    
    def __init__(
        self,
        track_id: int,
        track_type: int,
        p: np.ndarray,
        p_err: np.ndarray,
        **kwargs
    ):        
        self.track_id = track_id
        self.track_type = track_type
        self.p = p
        self.p_err = p_err
        
    def print(self):
        return f"RecTrack(track_id={self.track_id}, track_type={self.track_type}, p={self.p}, p_err={self.p_err})"
    
    
if __name__ == "__main__":
    a = RecTrack(1, 1, np.array([1, 2, 3]), np.array([0.1, 0.2, 0.3]))
    print(a.print())