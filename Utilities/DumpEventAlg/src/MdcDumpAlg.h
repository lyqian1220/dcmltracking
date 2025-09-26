//-------------------------------------------------------------
// Dump all the properties in MCParticle, MdcMcHit and MdcDigi
//-------------------------------------------------------------
#include "GaudiKernel/Algorithm.h"
#include <fstream>
#include <string>

class IMdcGeomSvc;
class IMdcCalibFunSvc;
class IRawDataProviderSvc;
class IPartPropSvc;
class MdcTrackUtil;

namespace HepPDT {
    class ParticleDataTable;
}

class MdcDumpAlg : public Algorithm
{
public:
    MdcDumpAlg(const std::string &name, ISvcLocator *pSvcLocator);
    StatusCode initialize();
    StatusCode execute();
    StatusCode finalize();

private:
    StatusCode initializeMdcGeomSvc();
    bool openCsvFile();

    // Services
    MdcTrackUtil *mdcTrackUtil{nullptr};
    IMdcGeomSvc *mdcGeomSvc{nullptr};
    IMdcCalibFunSvc *mdcCalibFunSvc{nullptr};
    IRawDataProviderSvc *rawDataProviderSvc{nullptr};
    IPartPropSvc *partPropSvc{nullptr};
    HepPDT::ParticleDataTable *particleDataTable{nullptr};

    bool isMdcGeomSvcNotInit{true}; // Flag to check if MdcGeomSvc is initialized
    std::string csvFileName; // output file name
    std::ofstream csvFile;   // output file stream
    int iEvent{0};           // current event sequence number
    int iFile{0};            // current file sequence number
    int maxBatchSize{50000}; // max number of events in one file
    int debug{0};
    int minHits{6};          // min number of hits for a good track
    int m_pdgCode;
    int nParticle;
    std::string ParticlePDGList; // List of particle PDG codes to consider
    std::vector<int> particlelist;
    std::map<std::tuple<int, int, int>, int> idTupleCount;

};
