// ------------------------------------------
// File: MultiParticleGun/MultiParticleGun.cpp
// Description:
//   Allows the user to "shoot" Monte Carlo particles and store the result
//   in the Transient Store.
// -------------------------------------------------------------
#include <string>
#include <sstream>
#include "MultiParticleGun.h"
#include "GeneratorModule/GeneratorName.h"

// Framework Related Headers:
#include "GaudiKernel/MsgStream.h"

// Other classes used by this class:
#include <math.h>
#include "CLHEP/Units/PhysicalConstants.h"

#include "CLHEP/Random/RandFlat.h"
#include "CLHEP/Random/RandGauss.h"
#include "BesRndmGenSvc/IBesRndmGenSvc.h"

#include "HepPDT/ParticleDataTable.hh"
#include "HepPDT/ParticleData.hh"
#ifndef ENABLE_BACKWARDS_COMPATIBILITY
typedef double HepDouble;
#endif
using HepMC::GenParticle;
using HepMC::GenVertex;
using namespace std;

DECLARE_COMPONENT( MultiParticleGun )
// File scope declarations:

//--------------------------------------------------------------------------
MultiParticleGun::MultiParticleGun(const std::string &name, ISvcLocator *pSvcLocator)
    : GenModule(name, pSvcLocator)
{
  //--------------------------------------------------------------------------
  declareProperty("Mode", m_Emode = MultiEnergyMode::PtMode);
  // in PtMode user specifies Pt theta and phi
  // in EMode user specifies E, theta and phi
  // defaults are set so that something is always generated

  // Multi particle properties
  declareProperty("ParticleNumber", m_nParticle = 2);
  declareProperty("ParticlePDGList", m_ParticlePDGList = "211");
  declareProperty("VertexMode", m_vertexGenMode = VertexMode::Fixed);

  declareProperty("Pt", m_requestedPt = 5.0);
  declareProperty("E", m_requestedE = 5.0);
  declareProperty("Phi", m_requestedPhi = 0.0);
  declareProperty("Theta", m_requestedTheta = 3.14 / 4.0);

  declareProperty("MinVertexR", m_MinVertexR = 0.);
  declareProperty("MaxVertexR", m_MaxVertexR = 810.);
  declareProperty("MinVertexZ", m_MinVertexZ = -100.);
  declareProperty("MaxVertexZ", m_MaxVertexZ = 100.);

  declareProperty("VertexX", m_requestedX = 0.0);
  declareProperty("VertexY", m_requestedY = 0.0);
  declareProperty("VertexZ", m_requestedZ = 0.0);
  declareProperty("Time", m_requestedT = 0.0);

  declareProperty("MinPt", m_minPt = 1.);
  declareProperty("MinE", m_minE = 1.);
  declareProperty("MinTheta", m_minTheta = 0.);
  declareProperty("MincosTheta", m_mincosTheta = -1.0);
  declareProperty("MinPhi", m_minPhi = 0.);
  declareProperty("MinDeltaPhi", m_minDeltaPhi = 0.);

  declareProperty("MaxPt", m_maxPt = 100.);
  declareProperty("MaxE", m_maxE = 100.);
  declareProperty("MaxTheta", m_maxTheta = CLHEP::pi);
  declareProperty("MaxcosTheta", m_maxcosTheta = 1.0);
  declareProperty("MaxPhi", m_maxPhi = CLHEP::twopi);
  declareProperty("MaxDeltaPhi", m_maxDeltaPhi = CLHEP::twopi);

  declareProperty("SigmaPt", m_sigmaPt = 0.1);
  declareProperty("SigmaE", m_sigmaE = 0.1);

  declareProperty("SigmaTheta", m_sigmaTheta = 0.1);
  declareProperty("SigmaPhi", m_sigmaPhi = 0.1);

  declareProperty("ModePt", m_PtGenMode = MultiParticleGunGenMode::FixedMode);
  declareProperty("ModeE", m_EGenMode = MultiParticleGunGenMode::FixedMode);
  declareProperty("ModeTheta", m_ThetaGenMode = MultiParticleGunGenMode::FixedMode);

  declareProperty("ModePhi", m_PhiGenMode = MultiParticleGunGenMode::FixedMode);
  // specifies type of distribution

  declareProperty("PdgCode", m_pdgCode = 211);
}

//--------------------------------------------------------------------------
MultiParticleGun::~MultiParticleGun()
{
}

//---------------------------------------------------------------------------
StatusCode MultiParticleGun::genInitialize()
{
  //---------------------------------------------------------------------------

  // Create the flat and gaussian generators
  MsgStream log(msgSvc(), name());

  static const bool CREATEIFNOTTHERE(true);
  StatusCode RndmStatus = service("BesRndmGenSvc", p_BesRndmGenSvc, CREATEIFNOTTHERE);
  if (!RndmStatus.isSuccess() || 0 == p_BesRndmGenSvc)
  {
    log << MSG::ERROR << " Could not initialize Random Number Service" << endmsg;
    return RndmStatus;
  }
  // Multi: Get the particle ID
  //
  cout << " Particle PDG List: " << m_ParticlePDGList << endl;
  cout << " m_PtGenMode: " << m_PtGenMode << endl;
  cout << " Mode: " << m_Emode << endl;
  std::istringstream iss(m_ParticlePDGList);
  std::string particleid;
  // std::vector<string> m_particleidlist;
  stringstream ss;

  while (iss >> particleid)
  {
    m_pdgCode = 0;
    ss.str("");
    ss.clear();
    ss << particleid;
    ss >> m_pdgCode;
    m_particlelist.push_back(m_pdgCode);
  }
  m_nParticle = m_particlelist.size();
  // Get the mass of the particle to be generated
  //
  for (int i = 0; i < m_nParticle; ++i)
  {
    m_pdgCode = m_particlelist[i];
    const HepPDT::ParticleData *particle = m_particleTable->particle(HepPDT::ParticleID(abs(m_particlelist[i])));
    m_mass.push_back(particle->mass().value());
  }

  //
  // Make sure the parameters are in a sensible range...
  //
  switch (m_Emode)
  {
  case MultiEnergyMode::PtMode:
    if (!m_PtGenMode && (m_minPt > m_requestedPt || m_maxPt < m_requestedPt) || m_maxPt < m_minPt)
    {
      log << MSG::ERROR << " Pt min and max out of range.  \n"
          << "     Will set Pt mode to Fixed!!!" << endmsg;
      m_PtGenMode = MultiParticleGunGenMode::FixedMode;
    }
    if (!m_ThetaGenMode && (m_minTheta > m_requestedTheta || m_maxTheta < m_requestedTheta) || m_maxTheta < m_minTheta)
    {
      log << MSG::ERROR << " Theta min and max out of range. \n"
          << "     Will set Theta mode to Fixed!!!" << endmsg;
      m_ThetaGenMode = MultiParticleGunGenMode::FixedMode;
    }
    if (!m_PhiGenMode && (m_minPhi > m_requestedPhi || m_maxPhi < m_requestedPhi) || m_maxPhi < m_minPhi)
    {
      log << MSG::ERROR << " Phi min and max out of range.  \n"
          << "     Will set Phi mode to Fixed!!!" << endmsg;
      m_PhiGenMode = MultiParticleGunGenMode::FixedMode;
    }
    if (m_maxDeltaPhi < m_minDeltaPhi || m_minDeltaPhi < 0.0 || m_maxDeltaPhi > CLHEP::twopi)
    {
      log << MSG::ERROR << " deltaPhi (dPhi) min and max out of range.  \n"
          << "     Will reset dPhi to [0, 2pi]!!!" << endmsg;
      m_minDeltaPhi = 0.0;
      m_maxDeltaPhi = CLHEP::twopi;
    }
    break;
  case MultiEnergyMode::EMode:
    if (!m_EGenMode && (m_minE > m_requestedE || m_maxE < m_requestedE) || m_maxE < m_minE)
    {
      log << MSG::ERROR << " E min and max out of range.  \n"
          << "     Will set E mode to Fixed!!!" << endmsg;
      m_EGenMode = MultiParticleGunGenMode::FixedMode;
    }
    if (!m_ThetaGenMode && (m_minTheta > m_requestedTheta || m_maxTheta < m_requestedTheta) || m_maxTheta < m_minTheta)
    {
      log << MSG::ERROR << " Theta min and max out of range. \n"
          << "     Will set Theta mode to Fixed!!!" << endmsg;
      m_ThetaGenMode = MultiParticleGunGenMode::FixedMode;
    }
    if (!m_PhiGenMode && (m_minPhi > m_requestedPhi || m_maxPhi < m_requestedPhi) || m_maxPhi < m_minPhi)
    {
      log << MSG::ERROR << " Phi min and max out of range.  \n"
          << "     Will set Phi mode to Fixed!!!" << endmsg;
      m_PhiGenMode = MultiParticleGunGenMode::FixedMode;
    }
    if (m_maxDeltaPhi < m_minDeltaPhi || m_minDeltaPhi < 0.0 || m_maxDeltaPhi > CLHEP::twopi)
    {
      log << MSG::ERROR << " deltaPhi (dPhi) min and max out of range.  \n"
          << "     Will reset dPhi to [0, 2pi]!!!" << endmsg;
      m_minDeltaPhi = 0.0;
      m_maxDeltaPhi = CLHEP::twopi;
    }
    break;
  }
  m_events = 0;
  return StatusCode::SUCCESS;
}

//---------------------------------------------------------------------------
StatusCode MultiParticleGun::callGenerator()
{
  //---------------------------------------------------------------------------

  ++m_events;

  m_fourMomList.clear();
  m_fourPosList.clear();
  double lastPhi = 0.0;
  // Save the random number seeds in the event
  for (int i = 0; i < m_nParticle; ++i)
  {
    CLHEP::HepRandomEngine *engine = p_BesRndmGenSvc->GetEngine("SINGLE");
    const long *s = engine->getSeeds();
    m_seeds.clear();
    m_seeds.push_back(s[0]);
    m_seeds.push_back(s[1]);

    // Generate values for vertex, default is fixed mode from (0,0,0)
    double vertexR,vertexPhi,vertexZ;
    switch( m_vertexGenMode ){
      case MultiVertexMode::PolarUmiformMode:
        vertexR = generateValue(MultiParticleGunGenMode::FlatMode, -999, -999, m_MinVertexR, m_MaxVertexR);
        vertexPhi = generateValue(MultiParticleGunGenMode::FlatMode, -999, -999, 0, CLHEP::twopi);
        vertexZ = generateValue(MultiParticleGunGenMode::FlatMode, -999, -999, m_MinVertexZ, m_MaxVertexZ);
        m_fourPos.set(vertexR * cos(vertexPhi), vertexR * sin(vertexPhi), vertexZ, m_requestedT);
        break;
      default:
        m_fourPos.set(m_requestedX,m_requestedY,m_requestedZ,m_requestedT);
        break;
    }
    m_fourPosList.push_back(m_fourPos);

    // Generate values for pt, theta and phi
    //
    // double pt,phi,theta,E,px,py,pz,p;
    double pt, phi, cosTheta, theta, E, px, py, pz, p;
    switch (m_Emode)
    {

    case MultiEnergyMode::PtMode:
      cout << "this is " << m_events << " event, and starts " << i << " generator" << endl;
      pt = generateValue(m_PtGenMode, m_requestedPt, m_sigmaPt,
                         m_minPt, m_maxPt);
      // theta = generateValue(m_ThetaGenMode,m_requestedTheta, m_sigmaTheta,
      //                           m_minTheta, m_maxTheta);
      cosTheta = generateValue(m_ThetaGenMode, m_requestedTheta, m_sigmaTheta,
                               m_mincosTheta, m_maxcosTheta);
      if(i == 0){                         
        phi = generateValue(m_PhiGenMode, m_requestedPhi, m_sigmaPhi,
                            m_minPhi, m_maxPhi);
      }
      else{
        double deltaPhi = generateValue(MultiParticleGunGenMode::FlatMode, -999, -999,
                                        m_minDeltaPhi, m_maxDeltaPhi);
        processPhi(deltaPhi, lastPhi);
      }  
      lastPhi = phi;
      // Transform to x,y,z coordinates
      //
      theta = acos(cosTheta);
      px = pt * cos(phi);
      py = pt * sin(phi);
      pz = pt / tan(theta);
      m_fourMom.setVectM(CLHEP::Hep3Vector(px, py, pz), m_mass[i]);
      m_fourMomList.push_back(m_fourMom);
      break;

    case MultiEnergyMode::EMode:
      E = generateValue(m_EGenMode, m_requestedE, m_sigmaE,
                        m_minE, m_maxE);
      theta = generateValue(m_ThetaGenMode, m_requestedTheta, m_sigmaTheta,
                            m_minTheta, m_maxTheta);
      if(i == 0){                         
        phi = generateValue(m_PhiGenMode, m_requestedPhi, m_sigmaPhi,
                            m_minPhi, m_maxPhi);
      }
      else{
        double deltaPhi = generateValue(MultiParticleGunGenMode::FlatMode, -999, -999,
                                        m_minDeltaPhi, m_maxDeltaPhi);
        processPhi(deltaPhi, lastPhi);
      }
      lastPhi = phi;

      // Transform to x,y,z coordinates
      //
      if (E * E - m_mass[i] * m_mass[i] < 0.)
      {
        MsgStream log(msgSvc(), name());
        log << MSG::ERROR << "You have Generated a Tachyon!! Increase energy or change particle ID" << endmsg;
        return StatusCode::FAILURE;
      }
      p = sqrt(E * E - m_mass[i] * m_mass[i]);
      px = p * sin(theta) * cos(phi);
      py = p * sin(theta) * sin(phi);
      pz = p * cos(theta);

      m_fourMom.setVectM(CLHEP::Hep3Vector(px, py, pz), m_mass[i]);
      m_fourMomList.push_back(m_fourMom);
      break;
    }
  }
  return StatusCode::SUCCESS;
}

//---------------------------------------------------------------------------
StatusCode MultiParticleGun::genFinalize()
{
  //---------------------------------------------------------------------------
  cout << " MultiParticleGun::genFinalize successful!" << endl;
  return StatusCode::SUCCESS;
}

//---------------------------------------------------------------------------
StatusCode MultiParticleGun::fillEvt(GenEvent *evt)
{
  //---------------------------------------------------------------------------
  // Note:  The vertex is owned by the event so the event is responsible
  // for deleting its memory
  evt->set_event_number(m_events); // Set the event number
  GenVertex *v1;
  for (int i = 0; i < m_nParticle; ++i)
  {
    v1 = new GenVertex(m_fourPosList[i]);

    std::cout << " MultiParticleGun::fillEvt --> " << std::endl;
    std::cout << " Particle number:: " << i << std::endl;
    std::cout << " Particle ID:: " << m_particlelist[i] << std::endl;
    std::cout << " Number of particles:: " << m_nParticle << std::endl;
    std::cout << " Event number:: " << m_events << std::endl;
    std::cout << " vertex.x = " << m_fourPosList[i].x()
              << " vertex.y = " << m_fourPosList[i].y()
              << " vertex.z = " << m_fourPosList[i].z()
              << " vertex.t = " << m_fourPosList[i].t() << std::endl;

    std::cout << " momentum.x = " << m_fourMomList[i].x()
              << " momentum.y = " << m_fourMomList[i].y()
              << " momentum.z = " << m_fourMomList[i].z()
              << " momentum.t = " << m_fourMomList[i].t() << std::endl;

    evt->add_vertex(v1);
    v1->add_particle_out(new GenParticle(m_fourMomList[i], m_particlelist[i], 1));

    std::cout << " particles_size = " << evt->particles_size()
              << " vertices_size = " << evt->vertices_size()
              << std::endl;

    evt->set_signal_process_id(SINGLE);
    evt->set_random_states(m_seeds);
  }
  return StatusCode::SUCCESS;
}

//---------------------------------------------------------------------------
double MultiParticleGun::generateValue(int mode, double val, double sigma,
                                       double min, double max)
{
  //---------------------------------------------------------------------------
  double tmp;
  int i = 0;
  CLHEP::HepRandomEngine *engine = p_BesRndmGenSvc->GetEngine("SINGLE");
  const int maxtries = 100;
  switch (mode)
  {
  case MultiParticleGunGenMode::FixedMode:
    return val;
  case MultiParticleGunGenMode::GaussMode:
    tmp = max + 1.0;
    i = 0;
    do
    {
      tmp = CLHEP::RandGauss::shoot(engine, (HepDouble)val, (HepDouble)sigma);
      i++;
    } while ((tmp < min) || (tmp > max) && (i < maxtries));
    if (i > maxtries)
    {
      MsgStream log(msgSvc(), name());
      log << MSG::ERROR << "Cant generate value in range (min, max) "
          << val << "\t" << min << "\t" << max << endmsg;
    }
    return tmp;
  case MultiParticleGunGenMode::FlatMode:
    tmp = CLHEP::RandFlat::shoot(engine, (HepDouble)min, (HepDouble)max);
    cout << "event number: " << m_events << " tmp: " << tmp << endl;
    return tmp;
  default:
    MsgStream log(msgSvc(), name());
    log << MSG::ERROR << "Unknown Generation Mode" << endmsg;
    return 0.;
  }
}

double MultiParticleGun::processPhi(double deltaPhi, double lastPhi)
{
  // Randomly decide to add or subtract deltaPhi
  CLHEP::HepRandomEngine *engine = p_BesRndmGenSvc->GetEngine("SINGLE");
  double sign = CLHEP::RandFlat::shoot(engine, 0.0, 1.0);
  double newphi = 0.0;
  if (sign < 0.5)
  {
    newphi = lastPhi + deltaPhi;
  }
  else
  {
    newphi = lastPhi - deltaPhi;
  }
  // Ensure phi is within the range [0, 2*pi]
  while (newphi < 0.0)
  {
    newphi += CLHEP::twopi;
  }
  while (newphi >= CLHEP::twopi)
  {
    newphi -= CLHEP::twopi;
  }
  return newphi;
}
