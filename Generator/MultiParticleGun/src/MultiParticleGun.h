// --------------------------------------------------
//
// File:  MultiParticleGun/MultiParticleGun.h
// Description:
//    This code is used to generate a single particle or a poissonly
//    distributed set of particles with pt, theta and phi selected as
//    specified by the JobOptionsService.  Three modes of generation are
//    possible:
//           FixedMode:  Generation with a fixed value
//           GaussianMode: Generation with a gaussian of specified mean and
//                         sigma
//           FlatMode: Generation of a flat distribution between a specified
//                     minimum and maximum value
//    The mode can be separately selected for pt, theta and phi.
// or for  E, theta and phi
// in PtMode user specifies Pt theta and phi
// in EMode user specifies E, theta and phi
//    The particle species can also be specified
//
//    The output will be stored in the transient event store so it can be
//    passed to the simulation.


#ifndef GENERATORMODULESMULTIPARTICLEGUN_H
#define GENERATORMODULESMULTIPARTICLEGUN_H

#include "GeneratorModule/GenModule.h"

#include "CLHEP/Random/RandFlat.h"
#include "CLHEP/Random/RandGauss.h"
#include "CLHEP/Vector/LorentzVector.h"
#include "CLHEP/Random/RanluxEngine.h"

class IBesRndmGenSvc;

struct MultiParticleGunGenMode {
  enum {FixedMode = 1, GaussMode = 2,FlatMode  = 3};
};
struct MultiEnergyMode {
  enum {EMode = 1, PtMode = 2};
};
struct MultiVertexMode {
  enum { Fixed = 1, PolarUmiformMode = 2 }; // PloarUmiformMode:Uniformly distributed along the rho and z directions in cylindrical coordinates.
};
struct VertexMode {
  enum { Fixed = 1, PolarUmiformMode = 2 }; // PloarUmiformMode:Uniformly distributed along the rho and z directions in cylindrical coordinates.
};

class MultiParticleGun:public GenModule {
public:
  MultiParticleGun(const std::string& name, ISvcLocator* pSvcLocator);
  virtual ~MultiParticleGun();
  virtual StatusCode genInitialize();
  virtual StatusCode callGenerator();
  virtual StatusCode genFinalize();
  virtual StatusCode fillEvt(GenEvent* evt);

private:
  // Setable Properties:
  double m_requestedPt;
  double m_requestedPhi;
  double m_requestedE;
  double m_requestedTheta;
  double m_requestedX;
  double m_requestedY;
  double m_requestedZ;
  double m_requestedT;
  double m_MinVertexR;
  double m_MaxVertexR;
  double m_MinVertexZ;
  double m_MaxVertexZ;
  double m_minPt;
  double m_minE;
  double m_minTheta;
  double m_mincosTheta;
  double m_minPhi;
  double m_maxE;
  double m_maxPt;
  double m_maxTheta;
  double m_maxcosTheta;
  double m_maxPhi;
  double m_sigmaPt;
  double m_sigmaE;
  double m_sigmaTheta;
  double m_sigmaPhi;
  int m_PtGenMode;
  int m_EGenMode;
  int m_ThetaGenMode;
  int m_PhiGenMode;
  int m_vertexGenMode;
  int m_pdgCode;
  int m_Emode;
  // event counter
  int m_events ;
  //Multi particle properties
  int m_nParticle;
  std::string m_ParticlePDGList;
  std::vector<int> m_particlelist;

  // Local Member Data:
  IBesRndmGenSvc* p_BesRndmGenSvc;
  std::vector<long int> m_seeds;

  std::vector<double> m_mass;
  CLHEP::HepLorentzVector m_fourMom;
  CLHEP::HepLorentzVector m_fourPos;
  std::vector<CLHEP::HepLorentzVector> m_fourMomList;
  std::vector<CLHEP::HepLorentzVector> m_fourPosList;

  // Private Methods:
  double generateValue(int mode,double val,double sigma,double min,double max);

};

#endif
