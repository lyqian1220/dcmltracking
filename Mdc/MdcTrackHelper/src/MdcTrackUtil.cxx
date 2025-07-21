#include "MdcTrackHelper/MdcTrackUtil.h"
#include "CLHEP/Units/PhysicalConstants.h"
#include "EventModel/EventHeader.h"
#include "GaudiKernel/Bootstrap.h"
#include "GaudiKernel/IDataProviderSvc.h"
#include "GaudiKernel/IPartPropSvc.h"
#include "GaudiKernel/ISvcLocator.h"
#include "GaudiKernel/MsgStream.h"
#include "GaudiKernel/SmartDataPtr.h"
#include "HepPDT/ParticleData.hh"
#include "HepPDT/ParticleDataTable.hh"
#include "Identifier/MdcID.h"
#include "MdcCalibFunSvc/IMdcCalibFunSvc.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "MdcRawEvent/MdcDigi.h"
#include "MdcRecEvent/RecMdcHit.h"
#include "MdcUtilitySvc/IMdcUtilitySvc.h"
#include "RawEvent/RawDataUtil.h"
#include "TVector3.h"
#include "TrackUtil/Helix.h"
#include <map>

using namespace std;
using namespace Event;

MdcTrackUtil *MdcTrackUtil::_myself = 0;

MdcTrackUtil *MdcTrackUtil::instance()
{
    if (0 == _myself)
    {
        _myself = new MdcTrackUtil();
    }
    return _myself;
}

MdcTrackUtil::MdcTrackUtil()
{
    GetMdcGeomSvc();
    GetMagneticFieldSvc();
    GetMdcCalibFunSvc();
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
int MdcTrackUtil::nLayerTrackPassed(const HepVector helix)
{
    double helixParam[5];
    for (int i = 0; i < 5; ++i)
        helixParam[i] = helix[i];

    return nLayerTrackPassed(helixParam);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
int MdcTrackUtil::nLayerTrackPassed(const double helix[5])
{
    int nLayer = 0;

    for (unsigned iLayer = 0; iLayer < 43; iLayer++)
    {
        // flightLength is the path length of track in the x-y plane
        // guess flightLength by the radius in middle of the wire.
        double rMidLayer = mdcGeomSvc->Layer(iLayer)->Radius();
        double flightLength = rMidLayer;

        HepPoint3D pivot(0., 0., 0.);
        double dz = helix[3];
        double c = CLHEP::c_light * 100.; // unit from m/s to cm/s
        double alpha = 1 / (c * Bz);      //~333.567
        double kappa = helix[2];
        double rc = (-1.) * alpha / kappa;
        // std::cout<<"MdcTrackUtil alpha   "<<alpha<<std::endl;
        double tanl = helix[4];
        double phi0 = helix[1];
        double phi = flightLength / rc + phi0; // turning angle
        double z = pivot.z() + dz - (alpha / kappa) * tanl * phi;

        double layerHalfLength = mdcGeomSvc->Layer(iLayer)->Length() / 2.;

        // std::cout<<"MdcTrackUtil length  "<<layerHalfLength<<std::endl;

        if (fabs(z) < fabs(layerHalfLength))
            ++nLayer;
    }

    return nLayer;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
HepVector MdcTrackUtil::patRecPar2BesPar(const HepVector &helixPar)
{
    HepVector helix(5, 0);
    double d0 = -helixPar[0]; // cm
    double phi0 = helixPar[1] + CLHEP::halfpi;
    double omega = Bz * helixPar[2] / -333.567;
    double z0 = helixPar[3]; // cm
    double tanl = helixPar[4];
    helix[0] = d0;
    helix[1] = phi0;
    helix[2] = omega;
    helix[3] = z0;
    helix[4] = tanl;
    // std::cout<<"helix   "<<helix<<std::endl;
    return helix;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
HepSymMatrix MdcTrackUtil::patRecErr2BesErr(const HepSymMatrix &err)
{
    // error matrix
    // std::cout<<" err1  "<<err<<" "<<err.nurow()<<std::endl;
    // V(Y)=S * V(X) * ST , mS = S , mVy = V(Y) , err() = V(X)
    // int n = err.num_row();
    HepSymMatrix mS(err.num_row(), 0);
    mS[0][0] = -1.; // dr0=-d0
    mS[1][1] = 1.;
    mS[2][2] = Bz / -333.567; // pxy -> cpa
    mS[3][3] = 1.;
    mS[4][4] = 1.;
    HepSymMatrix mVy = err.similarity(mS);
    // std::cout<<" err2  "<<n<<" "<<mVy<<std::endl;
    return mVy;
}

/// Get particle properties
bool MdcTrackUtil::getParticleProperty(const Event::McParticle *mcParticle,
                                       int &pid, int &charge)
{
    IPartPropSvc *iPartPropSvc;
    static const bool CREATEIFNOTTHERE(true);
    StatusCode PartPropStatus = Gaudi::svcLocator()->service(
        "PartPropSvc", iPartPropSvc, CREATEIFNOTTHERE);
    if (!PartPropStatus.isSuccess() || 0 == iPartPropSvc)
    {
        std::cout << " Could not initialize Particle Properties Service"
                  << std::endl;
        return false;
    }
    HepPDT::ParticleDataTable *particleDataTable = iPartPropSvc->PDT();
    std::string p_name;
    pid = mcParticle->particleProperty();
    if (particleDataTable->particle(pid))
    {
        charge = particleDataTable->particle(pid)->charge();
    }
    else if (particleDataTable->particle(-pid))
    {
        charge = (-1) * particleDataTable->particle(-pid)->charge();
    }
    return true;
} // end of getParticleProperty

/// Get position and momentum of poca point of helix to origin
bool MdcTrackUtil::getTruthPOCAPositionAndMomentum(
    const Event::McParticle *mcParticle, HepPoint3D &poca,
    CLHEP::Hep3Vector &momentum)
{
    /// Get mcParticle property
    int pid, charge = -999;
    if (!getParticleProperty(mcParticle, pid, charge))
        return false;
    if (charge == -999)
        charge = 1;

    /// Create a helix
    Helix *helix = new Helix(mcParticle->initialPosition().v(),
                             mcParticle->initialFourMomentum().v(), charge);
    /// convert the pivot to origin
    helix->pivot(HepPoint3D(0., 0., 0.));
    /// Get position and momentum of poca point of helix closest to origin
    poca = helix->x();
    momentum = helix->momentum();
    // std::cout<<" MdcTrackUtil::getTruthPOCAPositionAndMomentum pid "
    //   << pid <<" charge "<< charge <<std::endl;
    // HepPoint3D pocaPosMcTest;
    // HepPoint3D pocaMomMcTest;
    // pocaPosMcTest = mcParticle->initialPosition().v();
    // pocaMomMcTest = mcParticle->initialFourMomentum().v();
    // std::cout<<" pocaPosMcTest "<<pocaPosMcTest.x()<<" "<<pocaPosMcTest.y()<<"
    // "<<pocaPosMcTest.z()<<std::endl; std::cout<<" pocaMomMcTest
    // "<<pocaMomMcTest.x()<<" "<<pocaMomMcTest.y()<<"
    // "<<pocaMomMcTest.z()<<std::endl; std::cout<<" poca "<<poca.x()<<"
    // "<<poca.y()<<" "<<poca.z()<<std::endl; std::cout<<" momentum
    // "<<momentum.mag()<<" "<<momentum.x()<<" "<<momentum.y()<<"
    // "<<momentum.z()<<std::endl;

    delete helix;
    return true;
} // end of getTruthPOCAPositionAndMomentum

/// Change pivot to 1st Mdc layer
bool MdcTrackUtil::pivotToMdcFirstLayer(const RecMdcTrack &recMdcTrack,
                                        HepPoint3D &pos, Hep3Vector &mom)
{

    HepPoint3D recMdcTrackPocaPos = recMdcTrack.poca();
    CLHEP::Hep3Vector recMdcTrackPocaMom = recMdcTrack.p3();

    Helix *helix =
        new Helix(recMdcTrackPocaPos, recMdcTrackPocaMom, recMdcTrack.charge());

    /// convert the pivot to origin
    double r = mdcGeomSvc->Layer(0)->Radius() / 10; // r at z=0,mm to cm

    // std::cout<<" r "<<r<<" phi0 "<<helix->phi0()<<"
    // "<<cos(helix->phi0()+PI/2.)<<std::endl; std::cout<<" x
    // "<<r*cos(helix->phi0()+PI/2.)<<" y
    // "<<r*sin(helix->phi0()+PI/2.)<<std::endl;
    helix->pivot(HepPoint3D(r * cos(helix->phi0() + M_PI / 2.),
                            r * sin(helix->phi0() + M_PI / 2.), 0.));

    /// Get position and momentum of poca point of helix cloest to origin
    pos = helix->x();
    mom = helix->momentum();
    return true;
}

double MdcTrackUtil::getKLDivergence(const DstMdcTrack *recMdcTrack1,
                                     const DstMdcTrack *recMdcTrack2)
{

    int debug = 0;
    double helix1[5];
    double helix2[5];
    if (debug)
    {
        std::cout << "helix " << endl;
    }
    for (int i = 0; i < 5; ++i)
    {
        helix1[i] = recMdcTrack1->helix(i);
        helix2[i] = recMdcTrack2->helix(i);
        if (debug)
            std::cout << i << " " << helix1[i] << " " << helix2[i] << std::endl;
    }
    const double rMdcMax = 80;
    const double zMdcMax = 240;
    const double kappaMax = 60; // FIXME
    // skip large parameter tracks
    if ((fabs(helix1[0] > rMdcMax) || fabs(helix2[0]) > rMdcMax))
        return 999; // out of MDC
    if ((fabs(helix1[2] > kappaMax) || fabs(helix2[2]) > kappaMax))
        return 999; // two low pt
    if ((fabs(helix1[3] > zMdcMax) || fabs(helix2[3]) > zMdcMax))
        return 999; // out of MDC

    // nomalize
    helix1[0] = (helix1[0] + rMdcMax) / (2 * rMdcMax);
    helix2[0] = (helix2[0] + rMdcMax) / (2 * rMdcMax);
    helix1[1] = (sin(helix1[1]) + 1) / 2.;
    helix2[1] = (sin(helix2[1]) + 1) / 2.;
    helix1[2] = (helix1[2] + kappaMax) / (2 * kappaMax);
    helix2[2] = (helix2[2] + kappaMax) / (2 * kappaMax);
    helix1[3] = (helix1[3] + zMdcMax) / (2 * zMdcMax);
    helix2[3] = (helix2[3] + zMdcMax) / (2 * zMdcMax);
    helix1[4] = ((helix1[4] / sqrt(1 + helix1[4] * helix1[4])) + 1) / 2.;
    helix2[4] = ((helix2[4] / sqrt(1 + helix2[4] * helix2[4])) + 1) / 2.;
    double sum = 0.;
    for (int i = 0; i < 5; ++i)
    {
        if (fabs(helix2[i]) > 1e-6)
        {
            sum += helix1[i] * log(helix1[i] / helix2[i]);
            if (debug)
                std::cout << "sum " << helix1[i] << " " << helix2[i] << " "
                          << log(helix1[i] / helix2[i]) << " " << sum << std::endl;
        }
        else
        {
            sum = 999; // illigal track prameter
            return sum;
        }
    }
    if (debug)
        std::cout << "KL=" << sum << std::endl;

    return sum;
}

double MdcTrackUtil::getJSDivergence(const DstMdcTrack *recMdcTrack1,
                                     const DstMdcTrack *recMdcTrack2)
{
    return 0.5 * (getKLDivergence(recMdcTrack1, recMdcTrack2) +
                  getKLDivergence(recMdcTrack2, recMdcTrack1));
}

/// return map of key=McParticle trackId and value=number of digit on this
/// particle
void MdcTrackUtil::getNHitOnMcParticle(
    std::vector<MdcDigi *> mdcDigiVec,
    std::map<int, int> &nHitOnMcParticle) const
{
    int debug = 0;

    // iterator of nHitOnMcParticle
    std::map<int, int>::iterator itMap;

    // loop over mdcDigi, put track index to the map
    MdcDigiCol::iterator itDigi = mdcDigiVec.begin();
    for (; itDigi != mdcDigiVec.end(); ++itDigi)
    {
        // unsigned layer=MdcID::layer((*itDigi)->identify());
        // unsigned wire=MdcID::wire((*itDigi)->identify());
        int trackIndex = (*itDigi)->getTrackIndex();
        if (trackIndex >= 1000)
            trackIndex -= 1000;
        if (trackIndex < 0)
            continue;
        itMap = nHitOnMcParticle.find(trackIndex); // key
        if (itMap != nHitOnMcParticle.end())
        {
            // trackIndex found in the map
            itMap->second += 1;
        }
        else
        {
            // first insert of this trackIndex
            nHitOnMcParticle.insert(std::make_pair(trackIndex, 1));
        }
    } // end of loop over mdcDigi

    if (debug)
    {
        // print the track index map
        itMap = nHitOnMcParticle.begin();
        for (; itMap != nHitOnMcParticle.end(); ++itMap)
        {
            std::cout << " trackIndex " << itMap->first << " nHitMap "
                      << itMap->second << std::endl;
        }
    }

    return;
} // end of getNHitOnMcParticle

// get nHit on rec track with same McParticle trackId
// nHitOnRecMdcTrackWithMcParticleId map: <RecMdcTrackId, <McParticle trackId,
// nHit> >
void MdcTrackUtil::getNHitOnRecMdcTrack(
    std::vector<MdcDigi *> mdcDigiVec, RecMdcTrackCol *recMdcTrackCol,
    std::map<int, std::map<int, int>> &nHitOnRecMdcTrackWithMcParticleId,
    std::map<int, std::map<int, int>> &nAxialHitOnRecMdcTrackWithMcParticleId,
    int debug)
{

    // int debug=0;
    if (0 == recMdcTrackCol || 0 == recMdcTrackCol->size())
    {
        cout << "in MdcTrackUtil::getNHitOnRecMdcTrack recMdcTrackCol=null" << endl;
        return;
    }

    std::map<int, int> trackIndexOfDigiMap; //<gid, McParticle track id>
    // loop over mdcDigi, put track index to the map
    MdcDigiCol::iterator itDigi = mdcDigiVec.begin();
    for (; itDigi != mdcDigiVec.end(); ++itDigi)
    {
        int gid = mdcGeomSvc->Wire(MdcID::layer((*itDigi)->identify()), MdcID::wire((*itDigi)->identify()))->Id();
        trackIndexOfDigiMap.insert(std::make_pair(gid, (*itDigi)->getTrackIndex()));
    } // end of loop over mdcDigi

    if (debug)
    {
        std::map<int, int>::iterator testIt; //<gid, McParticle track id>
        // std::cout << "Size of the map: " << trackIndexOfDigiMap.size() <<
        // std::endl;
        std::map<int, int> count_trackIndexMap;
        for (testIt = trackIndexOfDigiMap.begin();
             testIt != trackIndexOfDigiMap.end(); ++testIt)
        {
            int gid = testIt->first;
            int trackIndex = testIt->second;
            if (trackIndex >= 1000)
                trackIndex -= 1000;
            // cout << "gid: " << gid << ", trackIndex: " << trackIndex << endl;
            count_trackIndexMap[trackIndex]++;
        }
        std::map<int, int>::iterator countIt;
        for (countIt = count_trackIndexMap.begin();
             countIt != count_trackIndexMap.end(); ++countIt)
        {
            // std::cout << "trackIndex: " << countIt->first << ", count: " <<
            // countIt->second << std::endl;
        }
    }

    // loop over rec mdc tracks
    std::map<int, std::map<int, int>>().swap(nHitOnRecMdcTrackWithMcParticleId); // initialize
    std::map<int, std::map<int, int>>().swap(nAxialHitOnRecMdcTrackWithMcParticleId);

    RecMdcTrackCol::iterator it = recMdcTrackCol->begin();
    for (; it != recMdcTrackCol->end(); ++it)
    {
        nHitOnRecMdcTrackWithMcParticleId.insert(
            std::make_pair((*it)->trackId(), std::map<int, int>()));
        std::map<int, std::map<int, int>>::iterator itMapMcTrackId =
            nHitOnRecMdcTrackWithMcParticleId.find((*it)->trackId());
        if (itMapMcTrackId == nHitOnRecMdcTrackWithMcParticleId.end())
        {
            return;
        }

        nAxialHitOnRecMdcTrackWithMcParticleId.insert(
            std::make_pair((*it)->trackId(), std::map<int, int>()));
        std::map<int, std::map<int, int>>::iterator itAxialMapMcTrackId =
            nAxialHitOnRecMdcTrackWithMcParticleId.find((*it)->trackId());
        if (itAxialMapMcTrackId == nAxialHitOnRecMdcTrackWithMcParticleId.end())
        {
            return;
        }

        // loop over rec mdc hits
        HitRefVec hits = (*it)->getVecHits();
        HitRefVec::iterator itHit = hits.begin();
        for (; itHit != hits.end(); ++itHit)
        {
            // get McParticle track id of this digi
            int layer = MdcID::layer((*itHit)->getMdcId());
            int cell = MdcID::wire((*itHit)->getMdcId());
            int gid = mdcGeomSvc->Wire(layer,cell)->Id();
            if (debug)
            {
                std::cout << "layer_cellRec: " << layer << "," << cell << std::endl;
            }
            std::map<int, int>::iterator itMapDigi = trackIndexOfDigiMap.find(gid);

            if (itMapDigi != trackIndexOfDigiMap.end())
            {
                int mcParticleTrackIndex = (*itMapDigi).second;
                if (mcParticleTrackIndex >= 1000)
                    mcParticleTrackIndex -= 1000;

                // store this McParticle track index to the map
                std::map<int, int>::iterator itMapMcTrackMcPartId =
                    (*itMapMcTrackId).second.find(mcParticleTrackIndex);
                if (itMapMcTrackMcPartId != (*itMapMcTrackId).second.end())
                {
                    itMapMcTrackMcPartId->second += 1;
                }
                else
                {
                    (*itMapMcTrackId)
                        .second.insert(std::make_pair(mcParticleTrackIndex, 1));
                }

                // store this McParticle track index to the axial map
                int layer = MdcID::layer((*itHit)->getMdcId());
                if (!((layer >= 0 && layer <= 7) || (layer >= 20 && layer <= 35)))
                {
                    std::map<int, int>::iterator itAxialMapMcTrackMcPartId =
                        (*itAxialMapMcTrackId).second.find(mcParticleTrackIndex);
                    if (itAxialMapMcTrackMcPartId !=
                        (*itAxialMapMcTrackId).second.end())
                    {
                        itAxialMapMcTrackMcPartId->second += 1;
                    }
                    else
                    {
                        (*itAxialMapMcTrackId)
                            .second.insert(std::make_pair(mcParticleTrackIndex, 1));
                    }
                } // end of axial hits

            } // end of loop over HitRefVec

        } // end of loop over rec mdc track

        if (debug)
        {
            std::map<int, std::map<int, int>>::iterator itOuter;
            for (itOuter = nHitOnRecMdcTrackWithMcParticleId.begin();
                 itOuter != nHitOnRecMdcTrackWithMcParticleId.end(); ++itOuter)
            {
                // output the trackId
                // iterate inner map
                cout << " rec track id " << itOuter->first << endl;
                std::map<int, int>::iterator itInner = (*itOuter).second.begin();
                for (; itInner != (*itOuter).second.end(); ++itInner)
                {
                    int key = itInner->first;
                    int value = itInner->second;
                    cout << "mc particle id: " << key << ", nHot: " << value << endl;
                }
            }
        }
    } // end loop over rec mdc track
    std::map<int, int>().swap(trackIndexOfDigiMap);
} // end of getNHitOnRecMdcTrack

/// get turn id of tracks
bool MdcTrackUtil::getTurnId(std::map<unsigned int, int> &turnIds, std::map<unsigned int, float> &scaledFltLens) const
{
    bool debug = false;

    IDataProviderSvc *eventSvc;
    StatusCode sc = Gaudi::svcLocator()->service("EventDataSvc", eventSvc);
    SmartDataPtr<Event::MdcMcHitCol> mdcMcHitCol(eventSvc, "/Event/MC/MdcMcHitCol");
    if (!mdcMcHitCol || 0 == mdcMcHitCol->size())
    {
        return false;
    }

    /// Make maps of trackid,fltLen and pointer of MdcMcHit
    std::map<int, std::map<double, MdcMcHit *>> mdcMcHitMap; // map of <trackid,<fltLen,MdcMcHit>>
    std::map<int, std::map<int, int>> mdcMcTrackPIDMap;      // map of <trackid,<PID,nHit>>
    // std::map<int , double > averageMomentum;      // map of <trackid,averageMomentum>
    // std::map<int, std::pair<double, int>> momAcc; // <trkId, {sumMom, nHit}>
    for (auto hit : *mdcMcHitCol)
    {
        if (1 == hit->getIsSecondary())
            continue;
        int trkId = hit->getTrackIndex();
        mdcMcHitMap[trkId][hit->getFlightLength() / 10.] = hit; // mm to cm
        ++mdcMcTrackPIDMap[trkId][hit->getCurrentTrackPID()];
        // TVector3 mom3D(hit->getMomentumX(), hit->getMomentumY(), hit->getMomentumZ());
        // momAcc[trkId].first  += mom3D.Mag();
        // momAcc[trkId].second += 1;
    }
    // for (auto &[id, p] : momAcc)
    // {
    // averageMomentum[id] = p.first / p.second;
    // }

    /// Create turnID
    for (auto &[trkId, fltHitMap] : mdcMcHitMap)
    {
        if (debug)
            std::cout << " track " << trkId << '\n';

        // Get PID with max nHit on this track
        const auto &pidMap = mdcMcTrackPIDMap[trkId];
        int maxPid = -1;
        int maxCnt = -1;
        for (const auto &[pid, cnt] : pidMap)
        {
            if (cnt > maxCnt)
            {
                maxCnt = cnt;
                maxPid = pid;
            }
        }

        int turnId = 1;
        int lastInOut = -999;

        for (auto &[fltLen, hit] : fltHitMap)
        {
            if (hit->getCurrentTrackPID() != maxPid)
                continue;

            // calculate scaled flight length
            TVector3 mom2D(hit->getMomentumX(), hit->getMomentumY(), 0.);
            int gid = mdcGeomSvc->Wire(MdcID::layer(hit->identify()), MdcID::wire(hit->identify()))->Id();
            double tanl = hit->getMomentumZ() / mom2D.Perp();
            double rho = fabs(333.564 * mom2D.Perp() * 0.001 / Bz); // radius of track
            double L0 = 2 * M_PI * rho;                             // flight length of one turn (cm)
            double L0_2D = L0 / sqrt(1 + tanl * tanl);
            double scaledFltLen = (fltLen / L0_2D) + (turnId - 1); // flight length ratio to one turn, corrected with nTurn
            // if is the min drift distance
            scaledFltLens[gid] = scaledFltLen;

            TVector3 pos2D(hit->getPositionX(), hit->getPositionY(), 0.);
            int inOrOut = (pos2D * mom2D > 0.1 * pos2D.Mag() * mom2D.Mag()) ? 1 : (pos2D * mom2D < -0.1 * pos2D.Mag() * mom2D.Mag()) ? -1
                                                                                                                                     : 0;
            if (lastInOut == -1 && inOrOut == 1)
            {
                ++turnId;
            }
            lastInOut = inOrOut;

            turnIds.emplace(gid, turnId * inOrOut);
            if (debug)
            {
                int layer = MdcID::layer(hit->identify());
                int wire = MdcID::wire(hit->identify());
                // std::cout<<"L0 "<<L0<<" pt "<<mom2D.Perp()<<" L0_2D "<<L0_2D<<std::endl;
                std::cout << "pid " << hit->getCurrentTrackPID() << " se " << hit->getIsSecondary()
                          << " layer " << layer << " wire " << wire
                          << " inout " << inOrOut << " turnId " << turnId
                          << " fltLen " << fltLen
                          << " scaled flt " << scaledFltLen << '\n';
            }
        } // end loop over fltLen
    } // end loop over MdcMcHit

    return true;
} // end of getTurnId

/// get maximum of delta momentum on tracks
bool MdcTrackUtil::getMaxDeltaMom(
    std::map<unsigned int, double> &maxDeltaMoms,
    std::map<unsigned int, double> &maxAngles,
    std::map<unsigned int, double> &sumDeltaMoms,
    std::map<unsigned int, double> &sumAngles) const
{
    IDataProviderSvc *eventSvc;
    StatusCode sc = Gaudi::svcLocator()->service("EventDataSvc", eventSvc);
    SmartDataPtr<Event::MdcMcHitCol> mdcMcHitCol(eventSvc,
                                                 "/Event/MC/MdcMcHitCol");
    if (!mdcMcHitCol || 0 == mdcMcHitCol->size())
        return false;

    // Make a map of trackid,fltLen and pointer of MdcMcHit
    std::map<int, std::map<double, MdcMcHit *>>
        mdcMcHitMap; // map of <trackid,<fltLen,MdcMcHit>>
    MdcMcHitCol::iterator iterMcHit = mdcMcHitCol->begin();
    for (; iterMcHit != mdcMcHitCol->end(); ++iterMcHit)
    {
        MdcMcHit *hit = *iterMcHit;
        std::map<int, std::map<double, MdcMcHit *>>::iterator hitMapOfTrackIter =
            mdcMcHitMap.find(hit->getTrackIndex());
        // insert a map
        if (hitMapOfTrackIter != mdcMcHitMap.end())
        {
            (*hitMapOfTrackIter)
                .second.insert(std::make_pair(hit->getFlightLength(), hit));
        }
        else
        {
            // new a map with track index
            std::map<double, MdcMcHit *> m2;
            m2.insert(std::make_pair(hit->getFlightLength(), hit));
            mdcMcHitMap.insert(std::make_pair(hit->getTrackIndex(), m2));
        }
    }

    std::map<int, std::map<double, MdcMcHit *>>::iterator it =
        mdcMcHitMap.begin();
    for (; it != mdcMcHitMap.end(); ++it)
    {
        // std::cout<<" track "<<it->first<<std::endl;
        double tmpDeltaMom = 0, maxDeltaMom = 0;
        double tmpAngle = 0, maxAngle = 0;
        double SumDeltaMom = 0, SumAngle = 0;
        std::map<double, MdcMcHit *>::iterator hitIt = it->second.begin();
        // loop over hits on track
        for (; hitIt != it->second.end(); ++hitIt)
        {
            MdcMcHit *hitPre = hitIt->second;
            TVector3 momPre(hitPre->getMomentumX(), hitPre->getMomentumY(),
                            hitPre->getMomentumZ());
            hitIt++;
            if (hitIt == it->second.end())
                break;
            MdcMcHit *hitPost = hitIt->second;
            TVector3 momPost(hitPost->getMomentumX(), hitPost->getMomentumY(),
                             hitPost->getMomentumZ());

            tmpDeltaMom = (momPost - momPre).Mag();
            SumDeltaMom += tmpDeltaMom;
            if (tmpDeltaMom > maxDeltaMom)
                maxDeltaMom = tmpDeltaMom;

            tmpAngle = abs(momPost.Angle(momPre)) / 3.1415926535 * 180.;
            SumAngle += tmpAngle;
            if (tmpAngle > maxAngle)
                maxAngle = tmpAngle;

            hitIt--;
        } // end loop over hit on rec track
        maxDeltaMoms.insert(std::make_pair(it->first, maxDeltaMom));
        maxAngles.insert(std::make_pair(it->first, maxAngle));
        sumDeltaMoms.insert(std::make_pair(it->first, SumDeltaMom));
        sumAngles.insert(std::make_pair(it->first, SumAngle));
    } // end loop over mdcMcHitMap
    return true;
} // end of getMaxDeltaMom

/// get delta momentum between first hit & last hit on tracks
bool MdcTrackUtil::getDistFirstToLastHit(
    std::map<unsigned int, double> &distF2Ls,
    std::map<unsigned int, double> &distL2Fs) const
{
    bool debug = false;

    IDataProviderSvc *eventSvc;
    StatusCode sc;
    sc = Gaudi::svcLocator()->service("EventDataSvc", eventSvc);
    SmartDataPtr<Event::MdcMcHitCol> mdcMcHitCol(eventSvc,
                                                 "/Event/MC/MdcMcHitCol");
    if (!mdcMcHitCol || 0 == mdcMcHitCol->size())
        return false;

    IPartPropSvc *iPartPropSvc;
    static const bool CREATEIFNOTTHERE(true);
    StatusCode PartPropStatus = Gaudi::svcLocator()->service(
        "PartPropSvc", iPartPropSvc, CREATEIFNOTTHERE);
    if (!PartPropStatus.isSuccess() || 0 == iPartPropSvc)
    {
        std::cout << " Could not initialize Particle Properties Service"
                  << std::endl;
        return false;
    }

    // get MdcUtilitySvc
    IMdcUtilitySvc *mdcUtilitySvc;
    sc = Gaudi::svcLocator()->service("MdcUtilitySvc", mdcUtilitySvc);
    if (!sc.isSuccess())
    {
        std::cout << "Could not get MdcUtilitySvc" << std::endl;
        return false;
    }
    // Make a map of trackid,fltLen and pointer of MdcMcHit
    std::map<int, std::map<double, MdcMcHit *>>
        mdcMcHitMap; // map of <trackid,<fltLen,MdcMcHit>>
    MdcMcHitCol::iterator iterMcHit = mdcMcHitCol->begin();
    for (; iterMcHit != mdcMcHitCol->end(); ++iterMcHit)
    {
        MdcMcHit *hit = *iterMcHit;
        std::map<int, std::map<double, MdcMcHit *>>::iterator hitMapOfTrackIter =
            mdcMcHitMap.find(hit->getTrackIndex());
        // insert a map
        if (hitMapOfTrackIter != mdcMcHitMap.end())
        {
            (*hitMapOfTrackIter)
                .second.insert(std::make_pair(hit->getFlightLength(), hit));
        }
        else
        {
            // new a map with track index
            std::map<double, MdcMcHit *> m2;
            m2.insert(std::make_pair(hit->getFlightLength(), hit));
            mdcMcHitMap.insert(std::make_pair(hit->getTrackIndex(), m2));
        }
    }

    std::map<int, std::map<double, MdcMcHit *>>::iterator it =
        mdcMcHitMap.begin();
    for (; it != mdcMcHitMap.end(); ++it)
    {
        double distF2L = 0, distL2F = 0, charge = 1;

        std::map<double, MdcMcHit *>::iterator hitIt = it->second.begin();
        MdcMcHit *firstHit = hitIt->second;
        HepPoint3D momPre(firstHit->getMomentumX(), firstHit->getMomentumY(),
                          firstHit->getMomentumZ());
        HepPoint3D posPre(firstHit->getPositionX(), firstHit->getPositionY(),
                          firstHit->getPositionZ());
        int pidPre = firstHit->getCurrentTrackPID();
        if (debug)
            cout << " First Hit: " << firstHit->getDigiIdx()
                 << " , flightLength: " << firstHit->getFlightLength()
                 << " , pid: " << pidPre << endl;

        hitIt = it->second.end();
        hitIt--;
        MdcMcHit *lastHit = hitIt->second;
        HepPoint3D momPost(lastHit->getMomentumX(), lastHit->getMomentumY(),
                           lastHit->getMomentumZ());
        HepPoint3D posPost(lastHit->getPositionX(), lastHit->getPositionY(),
                           lastHit->getPositionZ());
        int pidPost = lastHit->getCurrentTrackPID();
        if (debug)
            cout << " Last Hit: " << lastHit->getDigiIdx()
                 << " , flightLength: " << lastHit->getFlightLength()
                 << " , pid: " << pidPost << endl;

        // from first hit to last hit
        HepPDT::ParticleDataTable *particleDataTable = iPartPropSvc->PDT();
        if (particleDataTable->particle(pidPre))
            charge = particleDataTable->particle(pidPre)->charge();
        else if (particleDataTable->particle(-pidPre))
            charge = (-1) * particleDataTable->particle(-pidPre)->charge();
        Helix *helixPre = new Helix(posPre, momPre, charge);
        HepVector helixP(5);
        helixP[0] = helixPre->dr();
        helixP[1] = helixPre->phi0();
        helixP[2] = helixPre->kappa();
        helixP[3] = helixPre->dz();
        helixP[4] = helixPre->tanl();
        HepSymMatrix helixErr(5, 0); // 5*5 zero
        int layer = MdcID::layer(firstHit->identify());
        int cell = MdcID::wire(firstHit->identify());
        distF2L = fabs(mdcUtilitySvc->doca(layer, cell, helixP, helixErr, true,
                                           false)); // cm -> mm (Output is cm)
        if (debug)
            cout << " distF2L: " << distF2L << endl;

        // from last hit to first hit
        if (particleDataTable->particle(pidPost))
            charge = particleDataTable->particle(pidPost)->charge();
        else if (particleDataTable->particle(-pidPost))
            charge = (-1) * particleDataTable->particle(-pidPost)->charge();
        Helix *helixPost = new Helix(posPost, momPost, charge);
        helixP[0] = helixPost->dr();
        helixP[1] = helixPost->phi0();
        helixP[2] = helixPost->kappa();
        helixP[3] = helixPost->dz();
        helixP[4] = helixPost->tanl();
        layer = MdcID::layer(lastHit->identify());
        cell = MdcID::wire(lastHit->identify());
        distL2F = fabs(mdcUtilitySvc->doca(layer, cell, helixP, helixErr, true,
                                           false)); // cm -> mm (Output is cm)
        if (debug)
            cout << " distL2F: " << distL2F << endl;

        // save info
        distF2Ls.insert(std::make_pair(it->first, distF2L));
        distL2Fs.insert(std::make_pair(it->first, distL2F));
    } // end loop over mdcMcHitMap
    return true;
} // end of getDistFirstToLastHit

/// get Similarity between two tracks by Extrapolating
int MdcTrackUtil::tagSimilarByExtrapolate(RecMdcTrack *trk1, RecMdcTrack *trk2,
                                          double rCut, double diffCut,
                                          bool debug)
{

    // get MdcUtilitySvc
    IMdcUtilitySvc *mdcUtilitySvc;
    StatusCode sc = Gaudi::svcLocator()->service("MdcUtilitySvc", mdcUtilitySvc);
    if (!sc.isSuccess())
    {
        std::cout << "Could not get MdcUtilitySvc" << std::endl;
        return false;
    }

    HepPoint3D posPoca1 = trk1->poca();
    Hep3Vector momPoca1 = trk1->p3();
    Helix *helix1 = new Helix(posPoca1, momPoca1, trk1->charge());
    if (debug)
        cout << " helix poca1: x(" << posPoca1.x() << "," << posPoca1.y() << ","
             << posPoca1.z() << ") , "
             << " p(" << momPoca1.x() << "," << momPoca1.y() << "," << momPoca1.z()
             << ")" << endl;

    HepPoint3D posPoca2 = trk2->poca();
    Hep3Vector momPoca2 = trk2->p3();
    Helix *helix2 = new Helix(posPoca2, momPoca2, trk2->charge());
    if (debug)
        cout << " helix poca2: x(" << posPoca2.x() << "," << posPoca2.y() << ","
             << posPoca2.z() << ") , "
             << " p(" << momPoca2.x() << "," << momPoca2.y() << "," << momPoca2.z()
             << ")" << endl;

    HepVector helixP(5);
    helixP[0] = helix1->dr();
    helixP[1] = helix1->phi0();
    helixP[2] = helix1->kappa();
    helixP[3] = helix1->dz();
    helixP[4] = helix1->tanl();
    HepSymMatrix helixErr(5, 0); // 5*5 zero
    double trackPhi = helix1->phi0() + pi / 2.;
    while (trackPhi < 0)
        trackPhi += 2 * pi;
    while (trackPhi > 2 * pi)
        trackPhi -= 2 * pi;

    int numSame = 0;
    HitRefVec hits = trk2->getVecHits();
    HitRefVec::iterator itHit = hits.begin();
    for (; itHit != hits.end(); itHit++)
    {
        RecMdcHit *hit = (*itHit);
        int layer = MdcID::layer(hit->getMdcId());
        int cell = MdcID::wire(hit->getMdcId());
        int wireId = mdcGeomSvc->Wire(layer, cell)->Id();
        double rLayer =
            mdcGeomSvc->Layer(layer)->Radius() / 10;      // r at z=0,mm to cm
        double doca = hit->getDoca();                     // cm (0-1cm)
        double driftDistLeft = hit->getDriftDistLeft();   // cm (0-1cm)
        double driftDistRight = hit->getDriftDistRight(); // cm (0-1cm)
        double zhit = hit->getZhit();
        double flightLength = hit->getFltLen();

        /// skip hits on the back (use flight length)
        HepPoint3D eastP =
            mdcGeomSvc->Wire(layer, cell)->Backward() / 10.; // east,to cm
        HepPoint3D westP =
            mdcGeomSvc->Wire(layer, cell)->Forward() / 10.; // west,to cm
        TVector3 end0(eastP.x(), eastP.y(), eastP.z());
        TVector3 end1(westP.x(), westP.y(), westP.z());
        double wirePhiZ =
            atan2((end0.y() + end1.y()) / 2., (end0.x() + end1.x()) / 2.);
        while (wirePhiZ < 0)
            wirePhiZ += 2 * pi;
        while (wirePhiZ > 2 * pi)
            wirePhiZ -= 2 * pi;

        double delta_phi = std::min(
            std::max(trackPhi, wirePhiZ) - std::min(trackPhi, wirePhiZ),
            std::min(trackPhi, wirePhiZ) - std::max(trackPhi, wirePhiZ) + 2 * pi);
        while (delta_phi < 0)
            delta_phi += 2 * pi;
        // if(debug) cout << " *trackPhi:" << trackPhi << " , wirePhiZ:" << wirePhiZ
        // << " , delta_phi:" << delta_phi << endl;
        if (delta_phi > pi / 2.)
            continue;

        bool passCellRequired = true;
        bool doSag = false; // Close wire sag
        double dist =
            fabs(mdcUtilitySvc->doca(layer, cell, helixP, helixErr,
                                     passCellRequired, doSag)); // Output is cm

        // ---- BESIII standard
        // double hitPhi = atan2(pos.Y(),pos.X());
        double hitPhi = trackPhi;
        if (hitPhi < 0)
            hitPhi += 2 * pi;
        if (hitPhi > 2 * pi)
            hitPhi -= 2 * pi;
        int lrAmbig = 2; // wire flag
        if (hitPhi <= wirePhiZ)
        {
            lrAmbig = 0;
        }
        else
        {
            lrAmbig = 1;
        }
        if (hitPhi < 1. && wirePhiZ > 5.)
            lrAmbig = 1; // if x axis is between pos and wire,
        if (hitPhi > 5. && wirePhiZ < 1.)
            lrAmbig = 0; // phi will has a jump of one of them.
        double reso =
            mdcCalibFunSvc->getSigma(layer, lrAmbig, dist * 10.) / 10.; // cm
        if (reso < 0.0050)
            reso = 0.0050;               // 50um at least
        double diff = fabs(doca - dist); // cm
        if (debug)
        {
            cout << "layer: " << layer << " ,cell: " << cell << " ,wireId: " << wireId
                 << " ,zhit: " << zhit << " ,rLayer: " << rLayer << endl;
            cout << "driftDistLeft: " << driftDistLeft
                 << " ,driftDistRight: " << driftDistRight
                 << " ,flightLength: " << flightLength << endl;
            cout << "doca: " << doca << " ,dist: " << dist << " ,diff: " << diff
                 << " ,reso: " << reso << " cm, R: " << diff / reso << endl
                 << endl;
        }

        if ((diff / reso) < rCut && diff < diffCut)
            numSame++;
    }
    if (debug)
        cout << "numSame:" << numSame << endl
             << endl;

    return numSame;
}


bool MdcTrackUtil::compareDigiId(MdcDigi *digi1, MdcDigi *digi2)
{
    int gid1 = GetMdcGeomSvc()->Wire(MdcID::layer(digi1->identify()), MdcID::wire(digi1->identify()))->Id();
    int gid2 = GetMdcGeomSvc()->Wire(MdcID::layer(digi2->identify()), MdcID::wire(digi2->identify()))->Id();
    return gid1 < gid2;
}

void MdcTrackUtil::sortMdcDigiVec(std::vector<MdcDigi*>& mdcDigiVec) {
    std::sort(mdcDigiVec.begin(), mdcDigiVec.end(), [util = MdcTrackUtil::instance()] (MdcDigi* digi1, MdcDigi* digi2) {
        return util->compareDigiId(digi1, digi2);
    });
}

IMdcCalibFunSvc *MdcTrackUtil::GetMdcCalibFunSvc()
{
    if (nullptr == mdcCalibFunSvc)
    {
        // MDC calibration function service
        StatusCode sc = Gaudi::svcLocator()->service("MdcCalibFunSvc", mdcCalibFunSvc);
        if (nullptr == mdcCalibFunSvc)
        {
            cout << "Could not load MdcCalibFunSvc in MdcTrackUtil!" << endl;
        }
    }
    return mdcCalibFunSvc;
}

IMdcGeomSvc *MdcTrackUtil::GetMdcGeomSvc()
{
    if (nullptr == mdcGeomSvc)
    {
        /// Get MdcGeomSvc
        Gaudi::svcLocator()->service("MdcGeomSvc", mdcGeomSvc).ignore();
        if (nullptr == mdcGeomSvc)
        {
            cout << "Could not load MdcGeomSvc!" << endl;
        }
    }
    return mdcGeomSvc;
}
IBesMagFieldSvc *MdcTrackUtil::GetMagneticFieldSvc()
{

    // Initialize magnetic flied
    if (nullptr == pIMF)
    {
        Gaudi::svcLocator()->service("MagneticFieldSvc", pIMF).ignore();
        if (nullptr == pIMF)
        {
            std::cout << " ERROR Unable to open Magnetic field service " << std::endl;
            return pIMF;
        }
    }
    // get Bz for Check TEMP, Bz may be changed by run
    double gaussToTesla = 1000.;
    Bz = pIMF->getReferField() * gaussToTesla;
    return pIMF;
}