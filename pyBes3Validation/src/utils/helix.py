import numpy as np
from math import cos, sin, atan2, sqrt, pi
import awkward as ak
from .utils import get_charge_from_pdg

class Helix:
    def __init__(self, position, momentum, charge, B_field = -1.0):
        self.pivot = np.array(position)
        self.a = np.zeros(5)
        self.Ea = np.zeros((5, 5))
        self.matrix_valid = False
        self.B_field = B_field
        self.update_parameters(position, momentum, charge)
        self.update_cache()

    def update_parameters(self, position, momentum, charge):
        self.pivot = np.array(position)
        perp = np.hypot(momentum[0], momentum[1])  # pt
        if perp != 0.0:
            self.a[0] = 0.0  # dr
            self.a[1] = self.fmod(atan2(-momentum[0], momentum[1]) + (pi * 4), (pi * 2))  # phi0
            self.a[3] = 0.0  # dz
            self.a[2] = charge / perp  # kappa
            self.a[4] = momentum[2] / perp  # tanlambda
        else:
            self.a[0] = 0.0
            self.a[1] = 0.0
            self.a[2] = charge * np.inf
            self.a[3] = 0.0  # dz
            self.a[4] = np.inf if momentum[2] >= 0 else -np.inf
        self.update_cache()
        # 添加动量幅值检查
        momentum_norm = np.linalg.norm(momentum)
        if momentum_norm < 1e-10:  # zero momentum
            self.a = np.array([0.0, 0.0, np.inf, 0.0, np.inf])
            self.update_cache()
            return

    def update_cache(self):
        self.ac = self.a.copy()
        self.cp = cos(self.ac[1])
        self.sp = sin(self.ac[1])
        alpha = -333.564

        if self.ac[2] != 0.0:
            self.pt = 1.0 / self.ac[2]
            self.r = alpha / self.ac[2]
        else:
            self.pt = np.inf
            self.r = np.inf

        # Calculate helix center (xc, yc)
        xc = self.pivot[0] + (self.ac[0] + self.r) * self.cp
        yc = self.pivot[1] + (self.ac[0] + self.r) * self.sp
        self.center = np.array([xc, yc, 0.0])

        if not np.isinf(self.ac[4]):
            self.cos_theta = self.ac[4] / np.sqrt(self.ac[4]**2 + 1.0)
        else:
            self.cos_theta = 0.0

    def pivot_to_origin(self):
        new_pivot = np.array([0.0, 0.0, 0.0])
        return self.update_pivot(new_pivot)

    def update_pivot(self, new_pivot):
        dr = self.ac[0]
        phi0 = self.ac[1]
        kappa = self.ac[2]
        dz = self.ac[3]
        tanlambda = self.ac[4]

        # 计算螺旋中心点
        rdr = dr + self.r
        phi = self.fmod(phi0 + (pi * 4), (pi * 2))
        csf0 = cos(phi)
        snf0_val = (1.0 - csf0) * (1.0 + csf0)
        snf0 = sqrt(snf0_val if snf0_val > 0.0 else 0.0)
        if phi > pi:
            snf0 = -snf0

        xc = self.pivot[0] + rdr * csf0
        yc = self.pivot[1] + rdr * snf0

        csf, snf = 1.0, 0.0
        if self.r != 0.0:
            csf = (xc - new_pivot[0]) / self.r
            snf = (yc - new_pivot[1]) / self.r
            norm = sqrt(csf**2 + snf**2)
            if norm != 0.0:
                csf /= norm
                snf /= norm
                phi = atan2(snf, csf)
            else:
                csf = 1.0
                snf = 0.0
                phi = 0.0
        else:
            csf = 1.0
            snf = 0.0
            phi = 0.0


        phid = self.fmod(phi - phi0 + (pi * 8), (pi * 2))
        if phid > pi:
            phid -= pi * 2

        # 更新参数
        drp = (self.pivot[0] + dr * csf0 + self.r * (csf0 - csf) - new_pivot[0]) * csf + \
              (self.pivot[1] + dr * snf0 + self.r * (snf0 - snf) - new_pivot[1]) * snf
        dzp = self.pivot[2] + dz - self.r * tanlambda * phid - new_pivot[2]

        ap = np.zeros(5)
        ap[0] = drp
        ap[1] = self.fmod(phi + (pi * 4), (pi * 2))
        ap[2] = kappa
        ap[3] = dzp
        ap[4] = tanlambda

        # 更新内部状态
        self.a = ap
        self.pivot = new_pivot
        self.update_cache()

        return self.a

    def fmod(self, x, y):
        return x - y * np.floor(x / y)

    @classmethod
    def from_mc_particle(cls, mc_particle: ak.Array):
        """        Create a Helix object from a McParticle object.
        Args:
            cls: The class itself, used for creating an instance.
            mc_particle (ak.Array): The McParticle object containing the necessary attributes.
        Returns:
            Helix: An instance of the Helix class initialized with the parameters from the McParticle.

        Note:
            mc_particle attributes: ['m_particleID', 'm_trackIndex', 'm_vertexIndex0', 'm_vertexIndex1',
            'm_statusFlags', 'm_xInitialPosition', 'm_yInitialPosition', 'm_zInitialPosition', 'm_tInitialPosition',
            'm_xFinalPosition', 'm_yFinalPosition', 'm_zFinalPosition', 'm_tFinalPosition',
            'm_xInitialMomentum', 'm_yInitialMomentum', 'm_zInitialMomentum', 'm_eInitialMomentum', 'm_mother', 'm_daughters']
        """
        # Ensure mc_particle is a single event
        if len(mc_particle) > 0:
            mc_particle = mc_particle[0]

        position = [mc_particle['m_xInitialPosition'],
                    mc_particle['m_yInitialPosition'],
                    mc_particle['m_zInitialPosition']]
        momentum = [mc_particle['m_xInitialMomentum'],
                    mc_particle['m_yInitialMomentum'],
                    mc_particle['m_zInitialMomentum']]
        charge = get_charge_from_pdg(mc_particle['m_particleID'])
        B_field = getattr(cls, 'B_field', -1.0)  # Default B_field if not set
        helix = cls(position, momentum, charge, B_field)

        # pivot to origin
        helix.pivot_to_origin()

        # print(f"Helix created with parameters: {helix.a.tolist()}")
        return helix