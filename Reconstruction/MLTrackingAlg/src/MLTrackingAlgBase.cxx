///---------------------------------------------------------------------------//
/// Description: Read machine learning output to do fit
/// Authors:
///   Liyan Qian <qianly@ihep.ac.cn>
///   Yao Zhang <zhangyao@ihep.ac.cn>
///   Zhaokey Zhang <zkzhang@ihep.ac.cn>
/// Created: 4.28.2025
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
#include "MdcRecEvent/RecMdcHit.h"
#include "MdcRecEvent/RecMdcTrack.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "MdcCalibFunSvc/IMdcCalibFunSvc.h"
#include "ReconEvent/ReconEvent.h"
#include "VertexFit/Helix.h"

DECLARE_COMPONENT(MLTrackingAlgBase)


MLTrackingAlgBase::MLTrackingAlgBase(const std::string &name, ISvcLocator *pSvcLocator) : Algorithm(name, pSvcLocator)
{
    declareProperty("debug", m_debug = false);
}

StatusCode MLTrackingAlgBase::initialize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackingAlgBase initialize()" << endmsg;

    /// Get RawDataProviderSvc
    StatusCode sc = service("RawDataProviderSvc", m_rawDataProviderSvc, true);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not load RawDataProviderSvc!" << endmsg;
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
    if (m_isMdcGeomSvcNotInit && initializeMdcGeomSvc() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }

    /// Get EventHeader
    SmartDataPtr<Event::EventHeader> eventHeader(eventSvc(), "/Event/EventHeader");
    if (!eventHeader)
    {
        log << MSG::WARNING << "Could not find Event Header" << endmsg;
    }
    else
    {
        m_eventHeader = eventHeader;
        log << MSG::INFO << " Run " << eventHeader->runNumber()
        << " Event " << eventHeader->eventNumber()<< endmsg;
    }

    /// prepare TDS
    if (prepareTDS() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }

    /// createDigiMap
    createDigiMap();

    return StatusCode::SUCCESS;
}

void MLTrackingAlgBase::createDigiMap()
{
    // clear digi map
    std::map<int, MdcDigi* >().swap(m_mdcDigiMap);

    /// set digi map
    MdcDigiVec mdcDigiVec = m_rawDataProviderSvc->getMdcDigiVec();
    MdcDigiVec::iterator iter = mdcDigiVec.begin();
    for(;iter!=mdcDigiVec.end();iter++ ) {
        MdcDigi* mdcDigi=(*iter);
        unsigned layer=MdcID::layer(mdcDigi->identify());
        unsigned cell=MdcID::wire(mdcDigi->identify());
        int gid = m_mdcGeomSvc->Wire(layer,cell)->Id();
        m_mdcDigiMap[gid] = mdcDigi;
    }

}

StatusCode MLTrackingAlgBase::initializeMdcCalibFunSvc()
{
    MsgStream log(msgSvc(), name());
    /// Get MdcGeomSvc
    StatusCode sc = service("MdcCalibFunSvc", m_mdcCalibFunSvc, true);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not load MdcCalibFunSvc!" << endmsg;
        return StatusCode::FAILURE;
    }
    return StatusCode::SUCCESS;
}


StatusCode MLTrackingAlgBase::initializeMdcGeomSvc()
{
    MsgStream log(msgSvc(), name());
    /// Get MdcGeomSvc
    StatusCode sc = service("MdcGeomSvc", m_mdcGeomSvc, true);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not load MdcGeomSvc!" << endmsg;
        return StatusCode::FAILURE;
    }
    m_isMdcGeomSvcNotInit = false; // Set the flag to false after initialization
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
        m_recMdcTrackCol = dynamic_cast<RecMdcTrackCol *>(aTrackCol);
    }
    else
    {
        m_recMdcTrackCol = new RecMdcTrackCol;
        sc = eventSvc()->registerObject(EventModel::Recon::RecMdcTrackCol, m_recMdcTrackCol);
        if (!sc.isSuccess())
        {
            cout << " Could not register RecMdcTrack collection" << endl;
            return StatusCode::FAILURE;
        }
    }
    sc = eventSvc()->findObject("/Event/Recon/RecMdcHitCol", aRecHitCol);
    if (aRecHitCol)
    {
        m_recMdcHitCol = dynamic_cast<RecMdcHitCol *>(aRecHitCol);
    }
    else
    {
        m_recMdcHitCol = new RecMdcHitCol;
        sc = eventSvc()->registerObject(EventModel::Recon::RecMdcHitCol, m_recMdcHitCol);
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

    // recMdcTrack.setPoca(poca);
    // recMdcTrack.setX(poca.x());//poca
    // recMdcTrack.setY(poca.y());
    // recMdcTrack.setZ(poca.z());
    // recMdcTrack.setR(sqrt(poca.x()*poca.x() + poca.y()*poca.y()));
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
void MLTrackingAlgBase::convertToRecMdcHit(const Hit hit, RecMdcHit &recMdcHit)
{
    int gid = hit.gid;
    if (gid < 0 || !m_mdcGeomSvc->Wire(gid)) {
        std::cout << "Invalid gid: " <<std::endl;
        return;
    }
    auto digiIt = m_mdcDigiMap.find(gid);
    if (digiIt == m_mdcDigiMap.end() || digiIt->second == nullptr) {
        std::cout << "No MdcDigi found for gid: " << gid << " in m_mdcDigiMap" << std::endl;
        return;
    }

    double driftDist = hit.driftDist;
    double driftDistErr = hit.driftDistErr;
    int layer = m_mdcGeomSvc->Wire(gid)->Layer();
    int cell = m_mdcGeomSvc->Wire(gid)->Cell();
    double driftT = m_mdcCalibFunSvc->distToDriftTime(driftDist*10,layer,cell,0,0); //mm to cm

    Identifier mdcId = MdcID::wire_id(layer, cell);

    recMdcHit.setStat(1);
    recMdcHit.setTdc(m_mdcDigiMap[gid]->getTimeChannel());
    recMdcHit.setAdc(m_mdcDigiMap[gid]->getChargeChannel());

    recMdcHit.setDriftT(driftT);
    recMdcHit.setTrkId(hit.recTrackId);
    recMdcHit.setFlagLR(2);
    recMdcHit.setDoca(0.);
    recMdcHit.setEntra(0.);
    recMdcHit.setZhit(hit.posZ);
    recMdcHit.setFltLen(0.);

    recMdcHit.setMdcId(mdcId);
    recMdcHit.setDriftDistLeft((-1) * driftDist);
    recMdcHit.setErrDriftDistLeft(driftDistErr);
    recMdcHit.setDriftDistRight(driftDist);
    recMdcHit.setErrDriftDistRight(driftDistErr);
    return;
}// end of convertToRecMdcHit
