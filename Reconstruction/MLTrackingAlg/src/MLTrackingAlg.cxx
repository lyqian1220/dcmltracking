////---------------------------------------------------------------------------//
////Description: Read machine learning output to do fit
////Author: Liyan Qian
////Created: 4.28.2025
////Modified:
////Comment:
//
#include "MLTrackingAlg.h"
#include "Identifier/MdcID.h"
#include "Identifier/Identifier.h"
#include "GaudiKernel/Bootstrap.h"
#include "GaudiKernel/IDataProviderSvc.h"
#include "GaudiKernel/IDataManagerSvc.h"
#include "GaudiKernel/ISvcLocator.h"
#include "GaudiKernel/RegistryEntry.h"
#include "GaudiKernel/SmartDataPtr.h"
#include "GaudiKernel/MsgStream.h"
#include "RawDataProviderSvc/IRawDataProviderSvc.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "VertexFit/Helix.h"

#include "TVector3.h"

#include <fstream>

DECLARE_COMPONENT(MLTrackingAlg)

MLTrackingAlg::MLTrackingAlg(const std::string &name, ISvcLocator *pSvcLocator) : MLTrackingAlgBase(name, pSvcLocator)
{
    declareProperty("debug", m_debug = false);
}

StatusCode MLTrackingAlg::initialize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackingAlg initialize()" << endmsg;

    /// Initialize MLTrackingAlgBase
    if (MLTrackingAlgBase::initialize() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }


    return StatusCode::SUCCESS;
}

StatusCode MLTrackingAlg::finalize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackingAlg finalize()" << endmsg;

    return StatusCode::SUCCESS;
}

StatusCode MLTrackingAlg::execute()
{
    StatusCode sc;
    MsgStream log(msgSvc(), name());

    /// Execute MLTrackingAlgBase
    if (MLTrackingAlgBase::execute() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }

    // TODO get MdcDigi and call ML tracking model to do the inference and get tracks and hits

    return StatusCode::SUCCESS;
}

void MLTrackingAlg::storeTrack(Tracks tracks, Hits hits)
{

    // Loop over the tracks in the current event
    for (auto &track : tracks)
    {

        if (m_debug)
        {
            std::cout << "Track " << track.recTrackId << std::endl;
        }

        RecMdcTrack *recMdcTrack = new RecMdcTrack();

        // Convert Track to RecMdcTrack
        convertToRecMdcTrack(track, *recMdcTrack);

        // Store hits to RecMdcHitCol
        HitRefVec hitRefVec;

        Hits hits; // TODO

        storeHits(track.recTrackId, hits, hitRefVec);
        recMdcTrack->setVecHits(hitRefVec);
        m_recMdcTrackCol->push_back(recMdcTrack);
    }

} // end of storeTrack

void MLTrackingAlg::storeHits(int currentTrackId, Hits hits, HitRefVec &hitRefVec)
{

    // TODO found the hits for the current trackId ...
    for (const Hit &hit : hits)
    {
        RecMdcHit *recMdcHit = new RecMdcHit();

        // Convert Hit to RecMdcHit
        convertToRecMdcHit(hit, *recMdcHit);
        m_recMdcHitCol->push_back(recMdcHit);
        hitRefVec.push_back(SmartRef<RecMdcHit>(recMdcHit));
    }
} // end of storeHits
