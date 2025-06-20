////---------------------------------------------------------------------------//
////Description: Read machine learning output to do fit
////Author: Liyan Qian <qianly@ihep.ac.cn>
////Created: 4.28.2025
////Modified:
////Comment:
//
#include "MLTrackReader.h"
#include "EventModel/EventModel.h"
#include "EventModel/EventHeader.h"
#include "GaudiKernel/Bootstrap.h"
#include "GaudiKernel/IDataManagerSvc.h"
#include "GaudiKernel/IDataProviderSvc.h"
#include "GaudiKernel/ISvcLocator.h"
#include "GaudiKernel/MsgStream.h"
#include "GaudiKernel/RegistryEntry.h"
#include "GaudiKernel/SmartDataPtr.h"
#include "Identifier/MdcID.h"
#include "Identifier/Identifier.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "MdcRecEvent/RecMdcHit.h"
#include "MdcRecEvent/RecMdcTrack.h"
#include "RawDataProviderSvc/IRawDataProviderSvc.h"
#include "ReconEvent/ReconEvent.h"
#include "VertexFit/Helix.h"

#include "TVector3.h"

#include <fstream>

DECLARE_COMPONENT(MLTrackReader)

MLTrackReader::MLTrackReader(const std::string &name, ISvcLocator *pSvcLocator) : MLTrackingAlgBase(name, pSvcLocator)
{
    declareProperty("MLTrackFile", m_MLTrackFile = "results.csv");
    declareProperty("MLHitsFile", m_MLHitsFile = "hits.csv");
    declareProperty("evtMax", m_evtMax = 10000);
}

StatusCode MLTrackReader::initialize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackReader initialize()" << endmsg;

    /// Initialize MLTrackingAlgBase
    if (MLTrackingAlgBase::initialize() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }

    /// Read ML tracks
    readTracksFromCSV(m_MLTrackFile);

    /// Read ML hits
    readHitsFromCSV(m_MLHitsFile);

    return StatusCode::SUCCESS;
}

StatusCode MLTrackReader::finalize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackReader finalize()" << endmsg;

    /// Finalize MLTrackingAlgBase
    if (MLTrackingAlgBase::finalize() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }

    return StatusCode::SUCCESS;
}

StatusCode MLTrackReader::execute()
{
    StatusCode sc;
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackReader execute() " << m_iEvent << endmsg;

    /// Execute MLTrackingAlgBase
    if (MLTrackingAlgBase::execute() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }

    long evt_label = static_cast<long>(abs(m_eventHeader->runNumber())) * 1000000LL +
                     static_cast<long>(abs(m_eventHeader->eventNumber()));

    /// Get the current event from the event map read from csv files
    m_trackMapIter = m_trackMap.find(evt_label);
    m_hitsMapIter = m_hitsMap.find(evt_label);

    if (m_debug)
    {
        std::cout << "evt_label:  " << evt_label << std::endl;
        MdcDigiVec mdcDigiVec = m_rawDataProviderSvc->getMdcDigiVec();
        MdcDigiVec::iterator iter = mdcDigiVec.begin();
        for (; iter != mdcDigiVec.end(); iter++)
        {
            MdcDigi *mdcDigi = (*iter);
            unsigned layer = MdcID::layer(mdcDigi->identify());
            unsigned cell = MdcID::wire(mdcDigi->identify());
            int gid = m_mdcGeomSvc->Wire(layer, cell)->Id();
            Identifier mdcId = MdcID::wire_id(layer, cell);
            std::cout << "mdcDigi::layer:" << layer << " cell:" << cell << " mdcId:" << mdcId.get_value() << std::endl;
        }
    }

    /// Check if the current event exists in the maps
    if (m_trackMapIter == m_trackMap.end() || m_hitsMapIter == m_hitsMap.end())
    {
        if (m_eventHeader->eventNumber() < m_evtMax)
        {
            std::cout << "MLTrackReader execute() - Event not found in maps (evt_label="
                      << evt_label << "). Skipping..." << std::endl;
            return StatusCode::SUCCESS;
        }
        std::cerr << "MLTrackReader execute() - No more events to process." << std::endl;
        return StatusCode::SUCCESS;
    }


    ++m_iEvent;
    return StatusCode::SUCCESS;
}

void MLTrackReader::readTracksFromCSV(const std::string fileName)
{
    std::ifstream file(fileName);
    if (!file.is_open())
    {
        std::cerr << "Error opening file: " << fileName << std::endl;
        exit(1);
    }

    std::string line;
    std::getline(file, line); // skip header

    // Parse each line of the CSV file
    while (std::getline(file, line))
    {
        std::istringstream iss(line);
        std::string cell;

        // Parse each field
        try
        {
            std::vector<std::string> row;
            while (std::getline(iss, cell, ','))
            {
                row.push_back(cell);
            }

            // data: event,t_event,t_particle,rec_trackIndex,purity,efficiency,nHitsRecOnMcParticle,nHitsOnMcParticle,allHitsRec,track,beta_sel,momx,momy,momz,posx,posy,posz,charge
            // set Track(recTrackId, nHits, momX, momY, momZ, posX, posY, posZ, charge);
            int event = std::stoi(row[0]);
            long t_event = static_cast<long>(std::stoi(row[1]));
            long run = static_cast<long>(9989);
            long evt_label = t_event * 1000000LL + run;

            int recTrackId = std::stoi(row[9]);
            Track track = {
                recTrackId,
                std::stoi(row[8]),                // nHits
                std::stod(row[11]),               // momX
                std::stod(row[12]),               // momY
                std::stod(row[13]),               // momZ
                std::stod(row[14]),               // posX
                std::stod(row[15]),               // posY
                std::stod(row[16]),               // posZ
                std::stod(row[17]) > 0.5 ? 1 : -1 // charge
            };
            m_trackMap[evt_label].push_back(track);
        }
        catch (const std::exception &e)
        {
            std::cerr << "readTracksFromCSV - Error parsing line: " << line << "\nError: " << e.what() << std::endl;
            exit(1);
        }
    } // end of while

    // initialize the iterator
    if (m_trackMap.empty())
    {
        std::cerr << "Error: m_trackMap is empty!" << std::endl;
        exit(1);
    }

    if (m_debug)
    {
        std::cout << "===read tracks map===" << std::endl;
        for (auto &outerPair : m_trackMap)
        {
            long eventId = outerPair.first;
            const Tracks &tracks = outerPair.second;

            for (const Track &track : tracks)
            {
                std::cout << "Event: " << eventId
                          << ", Track ID: " << track.recTrackId
                          << ", momX=" << track.momX
                          << ", momY=" << track.momY
                          << ", momZ=" << track.momZ
                          << ", posX=" << track.posX
                          << ", posY=" << track.posY
                          << ", posZ=" << track.posZ
                          << ", charge=" << track.charge
                          << std::endl;
            }
        }
    }
}

void MLTrackReader::readHitsFromCSV(const std::string fileName)
{
    std::ifstream file(fileName);
    if (!file.is_open())
    {
        std::cerr << "Error opening file: " << fileName << std::endl;
        exit(1);
    }

    std::string line;
    std::getline(file, line); // skip header

    // Parse each line of the CSV file
    while (std::getline(file, line))
    {
        std::istringstream iss(line);
        std::string cell;

        // Parse each field
        try
        {
            std::vector<std::string> row;
            while (std::getline(iss, cell, ','))
            {
                row.push_back(cell);
            }

            long t_event = static_cast<long>(std::stoi(row[1]));
            long run = static_cast<long>(9989);
            long evt_label = t_event * 1000000LL + run;

            if (1 == std::stoi(row[7])) // ifRec == 1
            {
                // event,t_event,t_particle,t_trackIndex,recTrackId,if_cond,p_beta,if_rec,p_momx,p_momy,p_momz,p_posx,p_posy,p_posz,
                // p_charge,t_gid,t_middle_x,t_middle_y,t_rawdriftDist,t_rawD    riftDistErr,t_tdc,p_ccoords_0,p_ccoords_1,p_ccoords_2
                // Hit hit = {recTrackId, trackIndex, if_rec, gid, driftDist, driftDistErr, tdc, charge, posz};
                int recTrackId = std::stoi(row[4]);
                Hit hit = {
                    recTrackId,
                    std::stoi(row[15]), // gid
                    std::stod(row[18]), // driftDist
                    std::stod(row[19]), // driftDistErr
                    std::stod(row[20]), // TDC
                    std::stod(row[13])  // posZ
                };
                m_hitsMap[evt_label][recTrackId].push_back(hit);
            }
        }
        catch (const std::exception &e)
        {
            std::cerr << "readHitsFromCSV - Error parsing line: " << line << "\nError: " << e.what() << std::endl;
            exit(1);
        }
    } // end of while

    // initialize the iterator
    if (m_hitsMap.empty())
    {
        std::cerr << "Error: m_hitsMap is empty!" << std::endl;
        exit(1);
    }

    if (m_debug)
    {
        std::cout << "===read hits map===" << std::endl;
        for (auto &outerPair : m_hitsMap)
        {
            long eventId = outerPair.first;
            const std::map<int, Hits> &innerMap = outerPair.second;
            for (auto &innerPair : innerMap)
            {
                int recTrackId = innerPair.first;
                const Hits &hits = innerPair.second;
                for (const Hit &hit : hits)
                {
                    cout << "Event: " << eventId << ", Track ID: " << recTrackId
                         << ", gid=" << hit.gid
                         << ", driftDist=" << hit.driftDist
                         << ", driftDistErr=" << hit.driftDistErr
                         << ", TDC=" << hit.TDC
                         << ", posZ=" << hit.posZ
                         << endl;
                }
            }
        }
    }
} // end of readHitsFromCSV

void MLTrackReader::storeTrack()
{

    // Loop over the tracks in the current event
    for (auto &track : m_trackMapIter->second)
    {

        // std::cout << "This is track  " <<track.recTrackId << std::endl;

        RecMdcTrack *recMdcTrack = new RecMdcTrack();

        int trackId = track.recTrackId;
        double px = track.momX;
        double py = track.momY;
        double pz = track.momZ;
        double x = track.posX;
        double y = track.posY;
        double z = track.posZ;
        double q = track.charge;
        double pt = std::sqrt(px * px + py * py);

        VFHelix helixOrigin(HepPoint3D(x, y, z), HepPoint3D(px, py, pz), q);
        helixOrigin.pivot(HepPoint3D(0., 0., 0.));

        double errorMat[15];
        for (int i = 0; i < 15; ++i)
        {
            errorMat[i] = 10;
        }
        recMdcTrack->setTrackId(trackId);
        recMdcTrack->setHelix(helixOrigin.a());
        recMdcTrack->setCharge(q);
        recMdcTrack->setPxy(helixOrigin.momentum().perp());
        recMdcTrack->setPx(helixOrigin.momentum().x());
        recMdcTrack->setPy(helixOrigin.momentum().y());
        recMdcTrack->setPz(helixOrigin.momentum().z());
        recMdcTrack->setP(helixOrigin.momentum().mag());
        recMdcTrack->setTheta(helixOrigin.momentum().theta());
        recMdcTrack->setPhi(helixOrigin.momentum().phi());

        // recMdcTrack->setPoca(poca);
        // recMdcTrack->setX(poca.x());//poca
        // recMdcTrack->setY(poca.y());
        // recMdcTrack->setZ(poca.z());
        // recMdcTrack->setR(sqrt(poca.x()*poca.x() + poca.y()*poca.y()));
        recMdcTrack->setPivot(HepPoint3D(0., 0., 0.));
        recMdcTrack->setVX0(0.); // pivot
        recMdcTrack->setVY0(0.);
        recMdcTrack->setVZ0(0.);


        recMdcTrack->setError(errorMat);
        recMdcTrack->setChi2(0);
        recMdcTrack->setNdof(track.nHits - 5);
        recMdcTrack->setStat(5);
        // recMdcTrack->setNster(nSt);
        recMdcTrack->setNhits(track.nHits);


        // Store hits to RecMdcHitCol
        HitRefVec hitRefVec;
        int nSt = 0; // Initialize the number of stereo hits
        storeHits(trackId, hitRefVec, nSt);
        recMdcTrack->setNster(nSt);
        recMdcTrack->setVecHits(hitRefVec);


        if (m_debug)
        {
            std::cout << " Iteration of HitsList ===" << std::endl;
            std::cout << "m_recMdcHitCol size:" << m_recMdcHitCol->size() << std::endl;

            // int hitIndex = -1;
            // for (auto it = m_recMdcHitCol->begin(); it != m_recMdcHitCol->end(); ++it)
            // {
            //     const RecMdcHit *hit = *it;
                // std::cout << "Hit #" << ++hitIndex << ":" << std::endl;
                // std::cout << "Track ID: " << hit->getTrkId() << std::endl;
                // std::cout << "gid: " << hit->getMdcId() << std::endl;
                // std::cout << "tdc: " << hit->getTdc() << std::endl;
                // std::cout << "driftDistLeft: " << hit->getDriftDistLeft() << std::endl;
                // std::cout << "driftDistRight: " << hit->getDriftDistRight() << std::endl;

            // }
        }

        // recMdcTrack->setVecHits(hitRefVec);

        m_recMdcTrackCol->push_back(recMdcTrack);


        if (m_debug)
        {
            std::cout << " Iteration of TrackList ===" << std::endl;
            std::cout << "m_recMdcTrackCol size:" << m_recMdcTrackCol->size() << std::endl;
            for (auto it = m_recMdcTrackCol->begin(); it != m_recMdcTrackCol->end(); ++it)
            {
                const auto &track = *it;
                std::cout << "  Track ID: " << track->trackId() << std::endl;
                std::cout << "  Momentum X: " << track->px() << std::endl;
                std::cout << "  Momentum Y: " << track->py() << std::endl;
                std::cout << "  Momentum Z: " << track->pz() << std::endl;
            }
        }

    }
} // end of storeTrack

void MLTrackReader::storeHits(int currentTrackId, HitRefVec &hitRefVec, int &nSt)
{

    auto it = m_hitsMapIter->second.find(currentTrackId);
    if (it == m_hitsMapIter->second.end())
    {
        std::cout << "No hits found for track ID: " << currentTrackId << std::endl;
        return;
    }

    Hits &hits = it->second;
    // sort
    std::sort(hits.begin(), hits.end(), [](MLTrackingAlgBase::Hit& a, MLTrackingAlgBase::Hit& b) {
            return a.gid < b.gid;
            });

    /// loop over hits
    for (const Hit &hit : hits)
    {
      RecMdcHit *recMdcHit = new RecMdcHit();

      // Convert Hit to RecMdcHit
      convertToRecMdcHit(hit, *recMdcHit);
      if(m_mdcGeomSvc->Wire(hit.gid)->Lyr()->Sup()->Type()) {
        ++nSt;
      }

      m_recMdcHitCol->push_back(recMdcHit);
      hitRefVec.push_back(SmartRef<RecMdcHit>(recMdcHit));
    }
    return;
} // end of storeHits
