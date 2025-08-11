///---------------------------------------------------------------------------//
/// Description: Read machine learning output to do fit
/// Authors:
///   Liyan Qian <qianly@ihep.ac.cn>
///   Yao Zhang <zhangyao@ihep.ac.cn>
///   Zhaokey Zhang <zkzhang@ihep.ac.cn>
/// Created: 28 Apirl 2025
///
#include "MLTrackingAlgBase.h"
#include "EventModel/EventModel.h"
#include "EventModel/EventHeader.h"
#include "Identifier/MdcID.h"
#include "Identifier/Identifier.h"
#include "GaudiKernel/IDataProviderSvc.h"
#include "RawDataProviderSvc/IRawDataProviderSvc.h"
#include "GaudiKernel/Bootstrap.h"
#include "GaudiKernel/IDataManagerSvc.h"
#include "GaudiKernel/ISvcLocator.h"
#include "GaudiKernel/RegistryEntry.h"
#include "GaudiKernel/SmartDataPtr.h"
#include "GaudiKernel/MsgStream.h"
#include "MdcRawEvent/MdcDigi.h"
#include "MdcRecEvent/RecMdcHit.h"
#include "MdcRecEvent/RecMdcTrack.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "MdcCalibFunSvc/IMdcCalibFunSvc.h"
#include "ReconEvent/ReconEvent.h"
#include "VertexFit/Helix.h"

DECLARE_COMPONENT(MLTrackingAlgBase)

MLTrackingAlgBase::MLTrackingAlgBase(const std::string &name, ISvcLocator *pSvcLocator) : Algorithm(name, pSvcLocator)
{
}

StatusCode MLTrackingAlgBase::initialize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackingAlgBase initialize()" << endmsg;

    /// Get RawDataProviderSvc
    StatusCode sc = service("RawDataProviderSvc", rawDataProviderSvc, true);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not load RawDataProviderSvc!" << endmsg;
        return StatusCode::FAILURE;
    }

    /// Get MdcCalibFunSvc
    sc = service("MdcCalibFunSvc", mdcCalibFunSvc, true);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not load MdcCalibFunSvc!" << endmsg;
        return StatusCode::FAILURE;
    }

    return StatusCode::SUCCESS;
}

StatusCode MLTrackingAlgBase::finalize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackingAlgBase finalize()" << endmsg;

    return StatusCode::SUCCESS;
}

StatusCode MLTrackingAlgBase::execute()
{
    StatusCode sc;
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackingAlgBase execute()" << endmsg;

    /// Initialize MdcGeomSvc if not already done
    if (isMdcGeomSvcNotInit && initializeMdcGeomSvc() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }

    /// Get EventHeader
    SmartDataPtr<Event::EventHeader> cureventHeader(eventSvc(), "/Event/EventHeader");
    if (!cureventHeader)
    {
        log << MSG::WARNING << "Could not find Event Header" << endmsg;
    }
    else
    {
        eventHeader = cureventHeader;
        log << MSG::INFO << " Run " << eventHeader->runNumber()
            << " Event " << eventHeader->eventNumber() << endmsg;
    }

    /// prepare TDS
    if (prepareTDS() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }

    /// Create Digi Map
    createDigiMap();
    return StatusCode::SUCCESS;
}

void MLTrackingAlgBase::createDigiMap()
{
    // clear digi map
    std::map<int, MdcDigi *>().swap(mdcDigiMap);

    /// set digi map
    MdcDigiVec mdcDigiVec = rawDataProviderSvc->getMdcDigiVec();
    MdcDigiVec::iterator iter = mdcDigiVec.begin();
    for (; iter != mdcDigiVec.end(); iter++)
    {
        MdcDigi *mdcDigi = (*iter);
        int layer = MdcID::layer(mdcDigi->identify());
        int cell = MdcID::wire(mdcDigi->identify());
        int gid = mdcGeomSvc->Wire(layer, cell)->Id();
        mdcDigiMap[gid] = mdcDigi;
    }
}
StatusCode MLTrackingAlgBase::initializeMdcGeomSvc()
{
    MsgStream log(msgSvc(), name());
    /// Get MdcGeomSvc
    StatusCode sc = service("MdcGeomSvc", mdcGeomSvc, true);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not load MdcGeomSvc!" << endmsg;
        return StatusCode::FAILURE;
    }
    isMdcGeomSvcNotInit = false; // Set the flag to false after initialization
    return StatusCode::SUCCESS;
}

StatusCode MLTrackingAlgBase::prepareTDS()
{
    /// Register RecMdcTrackCol and RecMdcHitCol to TDS
    DataObject *aReconEvent;
    StatusCode sc = eventSvc()->findObject("/Event/Recon", aReconEvent);
    if (aReconEvent == NULL)
    {
        aReconEvent = new ReconEvent();
        StatusCode sc = eventSvc()->registerObject("/Event/Recon", aReconEvent);
        if (sc != StatusCode::SUCCESS)
        {
            cout << "Could not register ReconEvent" << endl;
            return StatusCode::FAILURE;
        }
    }

    /// Clear previous RecMdcTrackCol and RecMdcHitCol if they exist
    DataObject *aTrackCol;
    DataObject *aRecHitCol;
    SmartIF<IDataManagerSvc> dataManSvc(eventSvc());
    sc = eventSvc()->findObject("/Event/Recon/RecMdcTrackCol", aTrackCol);
    if (aTrackCol != NULL)
    {
        sc = dataManSvc->clearSubTree("/Event/Recon/RecMdcTrackCol");
        sc = eventSvc()->unregisterObject("/Event/Recon/RecMdcTrackCol");
    }
    sc = eventSvc()->findObject("/Event/Recon/RecMdcHitCol", aRecHitCol);
    if (aRecHitCol != NULL)
    {
        sc = dataManSvc->clearSubTree("/Event/Recon/RecMdcHitCol");
        sc = eventSvc()->unregisterObject("/Event/Recon/RecMdcHitCol");
    }

    /// Get RecMdcTrackCol and RecMdcHitCol
    sc = eventSvc()->findObject("/Event/Recon/RecMdcTrackCol", aTrackCol);
    if (aTrackCol)
    {
        recMdcTrackCol = dynamic_cast<RecMdcTrackCol *>(aTrackCol);
    }
    else
    {
        recMdcTrackCol = new RecMdcTrackCol;
        sc = eventSvc()->registerObject(EventModel::Recon::RecMdcTrackCol, recMdcTrackCol);
        if (!sc.isSuccess())
        {
            cout << " Could not register RecMdcTrack collection" << endl;
            return StatusCode::FAILURE;
        }
    }
    sc = eventSvc()->findObject("/Event/Recon/RecMdcHitCol", aRecHitCol);
    if (aRecHitCol)
    {
        recMdcHitCol = dynamic_cast<RecMdcHitCol *>(aRecHitCol);
    }
    else
    {
        recMdcHitCol = new RecMdcHitCol;
        sc = eventSvc()->registerObject(EventModel::Recon::RecMdcHitCol, recMdcHitCol);
        if (!sc.isSuccess())
        {
            cout << " Could not register RecMdcHit collection" << endl;
            return StatusCode::FAILURE;
        }
    }
    return StatusCode::SUCCESS;
}

// define a utility functions to convert a Track to RecMdcTrack
void MLTrackingAlgBase::convertToRecMdcTrack(const Track &track, RecMdcTrack &recMdcTrack)
{
    int trackId = track.recTrackId;
    double px = track.momX;
    double py = track.momY;
    double pz = track.momZ;
    double x = track.posX;
    double y = track.posY;
    double z = track.posZ;
    double q = track.charge;

    double pt = std::sqrt(px * px + py * py);
    if (fabs(pt) < 1e-6)
    {
        std::cout << "Error: Transverse momentum (p_T) is zero!" << std::endl;
    }

    VFHelix helixOrigin(HepPoint3D(x, y, z), HepPoint3D(px, py, pz), q);
    helixOrigin.pivot(HepPoint3D(0., 0., 0.));

    double errorMat[15];
    for (int i = 0; i < 15; ++i)
    {
        errorMat[i] = 100.;
    }
    if (fabs(helixOrigin.momentum().perp()) < 1.e-6)
    {
        std::cout << "Error: helix momentum (p_T) is zero!" << std::endl;
    }
    recMdcTrack.setTrackId(trackId);
    recMdcTrack.setHelix(helixOrigin.a());
    recMdcTrack.setCharge(q);
    recMdcTrack.setPxy(helixOrigin.momentum().perp());
    recMdcTrack.setPx(helixOrigin.momentum().x());
    recMdcTrack.setPy(helixOrigin.momentum().y());
    recMdcTrack.setPz(helixOrigin.momentum().z());
    recMdcTrack.setP(helixOrigin.momentum().mag());
    recMdcTrack.setTheta(helixOrigin.momentum().theta());
    recMdcTrack.setPhi(helixOrigin.momentum().phi());
    if (debug)
    {
        std::cout<<"helixOrigin a "<<helixOrigin.a()[0]<<" "<<helixOrigin.a()[1]<<" "
            <<helixOrigin.a()[2]<<" "<<helixOrigin.a()[3]<<" "<<helixOrigin.a()[4]<<std::endl;
        std::cout<<"helixOrigin pos "<<x<<" "<<y<<" "<<z<<std::endl;
        std::cout<<"            mom "<<px<<" "<<py<<" "<<pz<<std::endl;
        std::cout<<"            set pxyz "<<helixOrigin.momentum().x()
            <<" "<<helixOrigin.momentum().y()
            <<" "<<helixOrigin.momentum().z()
            <<std::endl;
    }

    HepPoint3D poca = helixOrigin.x(0.);
    recMdcTrack.setPoca(poca);
    recMdcTrack.setX(poca.x());//poca
    recMdcTrack.setY(poca.y());
    recMdcTrack.setZ(poca.z());
    recMdcTrack.setR(sqrt(poca.x()*poca.x() + poca.y()*poca.y()));
    recMdcTrack.setPivot(HepPoint3D(0., 0., 0.));
    recMdcTrack.setVX0(0.); // pivot
    recMdcTrack.setVY0(0.);
    recMdcTrack.setVZ0(0.);
    recMdcTrack.setError(errorMat);
    // recMdcTrack.setError(mVy);
    // recMdcTrack.setChi1(chisq);
    // recMdcTrack.setNdof(nDof);
    // recMdcTrack.setStat(tkStat);
    recMdcTrack.setNhits(track.nHits);
    return;
}

// define a utility function to convert a Hit to RecMdcHit
void MLTrackingAlgBase::convertToRecMdcHit(const Hit &hit, RecMdcHit &recMdcHit)
{
    int gid = hit.gid;

    auto digiIt = mdcDigiMap.find(gid);
    if (digiIt == mdcDigiMap.end() || nullptr == digiIt->second)
    {
        std::cout << "No MdcDigi found for gid: " << gid << " in mdcDigiMap" << std::endl;
        return;
    }

    int layer = mdcGeomSvc->Wire(gid)->Layer();
    int cell = mdcGeomSvc->Wire(gid)->Cell();
    recMdcHit.setStat(1);
    recMdcHit.setTdc(mdcDigiMap[gid]->getTimeChannel());
    recMdcHit.setAdc(mdcDigiMap[gid]->getChargeChannel());

    recMdcHit.setDriftT(mdcCalibFunSvc->distToDriftTime(hit.driftDist * 10, layer, cell, 0, 0)); // mm to cm
    recMdcHit.setTrkId(hit.recTrackId);
    recMdcHit.setFlagLR(2);
    recMdcHit.setDoca(0.);
    recMdcHit.setEntra(0.);
    recMdcHit.setZhit(hit.posZ);
    recMdcHit.setFltLen(0.); // FIXME

    recMdcHit.setMdcId(MdcID::wire_id(layer, cell));
    recMdcHit.setDriftDistLeft(-1. * hit.driftDist);
    recMdcHit.setErrDriftDistLeft(hit.driftDistErr);
    recMdcHit.setDriftDistRight(hit.driftDist);
    recMdcHit.setErrDriftDistRight(hit.driftDistErr);

    return;
}

void MLTrackingAlgBase::storeTrack(const Track track)
{
    if (debug)
    {
        std::cout << "MLTrackingAlgBase::storeTrack " << track.recTrackId << std::endl;
    }

    RecMdcTrack *recMdcTrack = new RecMdcTrack();
    convertToRecMdcTrack(track, *recMdcTrack);

    HitRefVec hitRefVec;
    storeHits(track.recTrackId, track.hits, hitRefVec);
    recMdcTrack->setVecHits(hitRefVec);
    recMdcTrackCol->push_back(recMdcTrack);
}


void MLTrackingAlgBase::storeHits(int currentTrackId, const Hits& hits, HitRefVec &hitRefVec)
{
    for (const Hit &hit : hits)
    {
        if (hit.recTrackId != currentTrackId) continue;

        RecMdcHit *recMdcHit = new RecMdcHit();
        convertToRecMdcHit(hit, *recMdcHit);
        recMdcHitCol->push_back(recMdcHit);
        hitRefVec.push_back(SmartRef<RecMdcHit>(recMdcHit));
    }
}

void MLTrackingAlgBase::printRecMdcTrackCol(){
    std::cout << "=====RdcMdcTrackCol===" << std::endl;
    std::cout << "nTrack:" << recMdcTrackCol->size() << std::endl;
    for (auto it = recMdcTrackCol->begin(); it != recMdcTrackCol->end(); ++it)
    {
        const auto &track = *it;
        std::cout << "  Track ID: " << track->trackId() << std::endl;
        std::cout << "  Momentum X: " << track->px() << std::endl;
        std::cout << "  Momentum Y: " << track->py() << std::endl;
        std::cout << "  Momentum Z: " << track->pz() << std::endl;
        int nhits = track->getVecHits().size();
        std::cout << nhits << " Hits: " << std::endl;
        for ( int i = 0; i < nhits; i++ )
        {
            const RecMdcHit *hit = track->getVecHits()[i];
            Identifier id(hit->getMdcId());
            int layer = MdcID::layer( id );
            int wire  = MdcID::wire( id );
            cout << "(" << layer << "," << wire << "," << hit->getStat()
                << ",lr:" << hit->getFlagLR() << ") ";
            std::cout << "tdc: " << hit->getTdc() << std::endl;
            std::cout << "driftDistLeft: " << hit->getDriftDistLeft() << std::endl;
            std::cout << "driftDistRight: " << hit->getDriftDistRight() << std::endl;
        }
    }
}
