#include "Genfit4MLUtil.h"
#include "BESIIIField.h"

#include <iostream>
#include <vector>
#include <fstream>
#include <sstream>
#include <map>
#include <execinfo.h>

#include <FieldManager.h>
#include <TGeoManager.h>
#include <MaterialEffects.h>
#include <TGeoMaterialInterface.h>

fs::path getProjectRootDir()
{
    // 1. 尝试从环境变量读取
    if ("" == std::getenv("PROJECT_ROOT"))
    {
        std::cerr << "Error: PROJECT_ROOT environment variable is not set." << std::endl;
        return fs::path();
    }
    if (const char *envDir = std::getenv("PROJECT_ROOT"))
    {
        return fs::path(envDir);
    }

    // 3. 回退到编译时默认路径
    return fs::path(DEFAULT_PROJECT_DIR);
}

void initializeGenfit(std::map<int, TVector3> &endPoint1s,
                      std::map<int, TVector3> &endPoint2s, int debug)
{
    // Get the project root directory
    fs::path projectDir = getProjectRootDir();

    // Initialize geometry
    new TGeoManager("Geometry", "BES geometry");
    auto geometryFile = (projectDir / "geometry/Bes3MdcGeom_200720.root").string();
    TGeoManager::Import(geometryFile.c_str());
    if (debug)
    {
        std::cout << "Import geometry from " << geometryFile << std::endl;
    }

    // Initialize the Material Effects
    genfit::MaterialEffects::getInstance()->init(new genfit::TGeoMaterialInterface());

    // Initialize the field manager
    genfit::FieldManager::getInstance()->useCache(true, 8);
    genfit::FieldManager::getInstance()->init(new BESIIIField((projectDir / "fieldMap/2008-05-27BESIII-field-Mode4.dat").c_str(), debug-10));

    // Initialize wire positions
    auto wirePosFile = (projectDir / "geometry/BESIII_MDC_wire_position.txt").string();
    if (debug)
    {
        std::cout << "Import wire position from " << wirePosFile << std::endl;
    }
    readWires(wirePosFile.c_str(), endPoint1s, endPoint2s);
}

void createHelix(TVector3 &pos, TVector3 &mom, double charge, Helix5 &helix5)
{
    double bField = 1.0; // Tesla
    double alpha = 10000. / 2.99792458 / bField;
    helix5.d0 = 0.;                                                                  // d0
    helix5.z0 = 0.;                                                                  // z0
    helix5.phi0 = fmod(atan2(-mom.X(), mom.Y()) + 4 * TMath::Pi(), 2 * TMath::Pi()); // phi0
    double perp(mom.Perp());
    if (perp != 0.0)
    {
        helix5.kappa = charge / perp; // kappa
        helix5.tanl = mom.Z() / perp; // tan lambda
    }
    else
    {
        helix5.kappa = charge * 1e9; // kappa
        if (mom.Z() >= 0)
        {
            helix5.tanl = 1e9; // tan lambda
        }
        else
        {
            helix5.tanl = -1e9; // tan lambda
        }
    }
    helix5.pivot = pos; // pivot
    helix5.mom = mom;   // momentum
}

void pivot(Helix5 &helix5, TVector3 newPivot)
{
    double bField = 1.0; // Tesla
    double alpha = 10000. / 2.99792458 / bField;

    const double dr = helix5.d0;
    const double phi0 = helix5.phi0;
    const double kappa = helix5.kappa;
    const double dz = helix5.z0;
    const double tanl = helix5.tanl;
    const TVector3 m_pivot = helix5.pivot;

    double m_pt = 1e10;
    double m_r = 1e10;
    if (fabs(kappa) > 1e-10)
    {
        m_pt = fabs(1. / kappa);
        m_r = alpha / kappa;
    }

    double rdr = dr + m_r;
    double phi = fmod(phi0 + 4 * TMath::Pi(), 2 * TMath::Pi());
    double csf0 = cos(phi);
    double snf0 = (1. - csf0) * (1. + csf0);
    snf0 = sqrt((snf0 > 0.) ? snf0 : 0.);
    if (phi > TMath::Pi())
    {
        snf0 = -snf0;
    }

    double xc = m_pivot.x() + rdr * csf0;
    double yc = m_pivot.y() + rdr * snf0;
    double csf, snf;
    if (fabs(m_r) > 1e-10)
    {
        csf = (xc - newPivot.x()) / m_r;
        snf = (yc - newPivot.y()) / m_r;
        double anrm = sqrt(csf * csf + snf * snf);
        if (fabs(anrm) > 1e-10)
        {
            csf /= anrm;
            snf /= anrm;
            phi = atan2(snf, csf);
        }
        else
        {
            csf = 1.0;
            snf = 0.0;
            phi = 0.0;
        }
    }
    else
    {
        csf = 1.0;
        snf = 0.0;
        phi = 0.0;
    }
    double phid = fmod(phi - phi0 + 8 * TMath::Pi(), 2 * TMath::Pi());
    if (phid > TMath::Pi())
    {
        phid = phid - 2 * TMath::Pi();
    }
    double drp = (m_pivot.x() + dr * csf0 + m_r * (csf0 - csf) - newPivot.x()) * csf + (m_pivot.y() + dr * snf0 + m_r * (snf0 - snf) - newPivot.y()) * snf;
    double dzp = m_pivot.z() + dz - m_r * tanl * phid - newPivot.z();

    helix5.d0 = drp;
    helix5.phi0 = fmod(phi + 4 * TMath::Pi(), 2 * TMath::Pi());
    helix5.kappa = kappa;
    helix5.z0 = dzp;
    helix5.tanl = tanl;
    helix5.pivot = newPivot;

    // TODO convert error matrix
    //  if (m_matrixValid) m_Ea = m_Ea.similarity(delApDelA(ap));
}

void handler(int sig)
{
    void *array[10];
    size_t size;

    // get void*'s for all entries on the stack
    size = backtrace(array, 10);

    // print out all the frames to stderr
    fprintf(stderr, "Error: signal %d:\n", sig);
    backtrace_symbols_fd(array, size, 2);
    exit(1);
}

void readWires(const char *geomFileName, std::map<int, TVector3> &endPoint1s, std::map<int, TVector3> &endPoint2s)
{
    std::ifstream file(geomFileName);

    if (!file.is_open())
    {
        std::cerr << "Error opening file: " << geomFileName << std::endl;
        return;
    }

    std::string line;

    while (std::getline(file, line))
    {
        std::istringstream ss(line);
        int gid;
        double x1, y1, z1, x2, y2, z2;

        // 读取第一列到 gid
        ss >> gid;

        // 读取第2, 3, 4列到 endPoint1
        ss >> x1 >> y1 >> z1;

        // 读取第5, 6, 7列到 endPoint2
        ss >> x2 >> y2 >> z2;

        // 将数据存储到向量中
        endPoint1s[gid] = TVector3(x1 / 10., y1 / 10., z1 / 10.);
        endPoint2s[gid] = TVector3(x2 / 10., y2 / 10., z2 / 10.);
    }

    int debug = 0;

    if (debug)
    {
        // 输出读取的数据
        for (const auto &pair : endPoint1s)
        {
            int gid = pair.first;
            TVector3 endPoint1 = (pair.second);
            TVector3 endPoint2 = (endPoint2s[gid]);

            std::cout << "gid: " << gid << ", endPoint1: (" << endPoint1.X() << ", "
                      << endPoint1.Y() << ", " << endPoint1.Z() << "), endPoint2: ("
                      << endPoint2.X() << ", " << endPoint2.Y() << ", " << endPoint2.Z() << ")" << std::endl;
        }
    }
}

void createTrackFromFile(const std::string &filename, genfit::Track *&fTrack, int lineNumber, int pdg, bool debug)
{
    std::ifstream file(filename);
    if (!file.is_open())
    {
        std::cerr << "Error opening file: " << filename << std::endl;
        return;
    }

    //    ,event,t_event,t_particle,matched_obj,purity,efficiency,nHitsRecOnMcParticle,nHitsOnMcParticle,allHitsRec,track,beta_sel,momx,momy,momz,posx,posy,posz,charge
    std::string line;

    // 跳过前lineNumber-1行
    for (int i = 0; i <= lineNumber; ++i)
    {
        if (!std::getline(file, line))
        {
            throw std::runtime_error("文件行数不足");
        }
    }

    // 读取目标行
    if (std::getline(file, line))
    {
        // split line by comma
        std::stringstream ss(line);
        std::string cell;
        std::vector<std::string> row;
        while (std::getline(ss, cell, ','))
        {
            row.push_back(cell);
        }
        std::cout << "row size " << row.size() << std::endl;
        // std::cout << "row " << row[0] << " " << row[1] << " " << row[2] << " " << row[3] << " " << row[4] << " " << row[5] << std::endl;
        // std::cout << "row " << row[6] << " " << row[7] << " " << row[8] << " " << row[9] << " " << row[10] << std::endl;
        // std::cout << "row " << row[11] << " " << row[12] << " " << row[13] << " " << row[14] << " " << row[15] << std::endl;
        // std::cout << "row " << row[16] << " " << row[17] << " " << row[18] << std::endl;

        double px, py, pz, x, y, z, charge;

        try
        {
            // 解析CSV数据
            px = std::stod(row[11]);
            py = std::stod(row[12]);
            pz = std::stod(row[13]);
            x = std::stod(row[14]);
            y = std::stod(row[15]);
            z = std::stod(row[16]);
            charge = std::stod(row[17]);
        }
        catch (const std::exception &e)
        {
            std::cerr << "Error parsing line: " << line << "\n";
            return;
        }
        charge = charge > 0.5 ? 1 : -1;
        // 打印径迹参数
        if (debug)
        {
            std::cout << "Track Parameters:\n";
            std::cout << "  px=" << px << ", py=" << py << ", pz=" << pz << "\n";
            std::cout << "  x=" << x << ", y=" << y << ", z=" << z << "\n";
            std::cout << "  charge=" << charge << "\n";
        }

        // trackrep for creating measurements
        genfit::RKTrackRep *rep = new genfit::RKTrackRep(pdg);
        genfit::MeasuredStateOnPlane *state = new genfit::MeasuredStateOnPlane(rep);

        // Error matrix for the state
        TMatrixDSym covM(6);
        for (int i = 0; i < 6; ++i)
        {
            covM(i, i) = 100;
        }

        rep->setPosMomCov(*state, TVector3(x, y, z), TVector3(px, py, pz), covM);
        TVector3 pos = rep->getPos(*state);
        TVector3 mom = rep->getMom(*state);
        std::cout << "pos " << pos.X() << " " << pos.Y() << " " << pos.Z() << std::endl;
        std::cout << "mom " << mom.X() << " " << mom.Y() << " " << mom.Z() << std::endl;

        fTrack = new genfit::Track(rep, pos, mom);
    }
    else
    {
        throw std::runtime_error("无法读取指定行");
    }

    return;
}

// 创建测量数据的函数
void createMeasurementsFromFile(const std::string &filename, std::map<int, TVector3> &endPoints1, std::map<int, TVector3> &endPoints2,
                                genfit::Track *fTrack, bool debug)
{
    std::ifstream file(filename);
    if (!file.is_open())
    {
        std::cerr << "Error opening file: " << filename << std::endl;
        return;
    }

    std::string line;
    // 跳过标题行
    std::getline(file, line);

    int nHits = 0;
    while (std::getline(file, line))
    {
        std::stringstream ss(line);
        std::string cell;
        std::vector<std::string> row;

        // 分割行
        while (std::getline(ss, cell, ','))
        {
            row.push_back(cell);
        }

        try
        {
            // 解析数据
            // int detID = std::stoi(row[4]); // layer
            // int hitID = std::stoi(row[15]);                 // gid
            // double driftDistance = std::stod(row[18]);      // drift distance
            // double driftDistanceError = std::stod(row[19]); // drift distance error
            // double isTruth = std::stod(row[3]);             // isTruth

            int detID = 0;
            int hitID = std::stoi(row[0]);                 // gid
            double driftDistance = std::stod(row[1]);      // drift distance
            double driftDistanceError = std::stod(row[2]); // drift distance error

            double isTruth = 1.;

            if (isTruth < 0.5)
            {
                if (debug)
                {
                    std::cout << "beta < 0.5, skip this hit" << std::endl;
                }
                continue;
            }

            std::cout << "gid " << hitID << " driftDistance " << driftDistance
                      << " driftDistanceError " << driftDistanceError << std::endl;
            // 端点坐标 - 这里需要根据你的实际数据结构调整
            TVector3 endPoint1 = endPoints1[hitID];
            TVector3 endPoint2 = endPoints2[hitID];

            double lrAmbig = 0.5; // 左右模糊度，根据实际情况设置

            if (debug)
            {
                std::cout << "Add wire measurement " << hitID
                          << " ep1(" << endPoint1.X() << ", " << endPoint1.Y() << ", " << endPoint1.Z()
                          << ") ep2(" << endPoint2.X() << ", " << endPoint2.Y() << ", " << endPoint2.Z()
                          << ") drift " << driftDistance << " driftErr " << driftDistanceError
                          << " lr " << lrAmbig << " detId " << detID << " hitId " << hitID << std::endl;
            }

            // 创建WireMeasurement
            genfit::WireMeasurementNew *wireMeas = new genfit::WireMeasurementNew(
                driftDistance, driftDistanceError, endPoint1, endPoint2, detID, hitID,
                nullptr);
            wireMeas->setLeftRightResolution(lrAmbig);

            // 创建TrackPoint并关联
            genfit::TrackPoint *trackPoint = new genfit::TrackPoint(wireMeas, fTrack);
            wireMeas->setTrackPoint(trackPoint);

            // 添加到track
            fTrack->insertPoint(trackPoint);
            nHits++;
        }
        catch (const std::exception &e)
        {
            std::cerr << "Error parsing line: " << line << "\n";
            continue;
        }
    }

    if (debug)
    {
        std::cout << "... done creating measurements. 共创建 " << nHits << " 个测量点\n";
    }
}

void getHelix5Parameter(genfit::StateOnPlane state, const genfit::RKTrackRep *rep, Helix5 &helix5)
{
    // 获取状态
    TVector3 pos = rep->getPos(state);
    TVector3 mom = rep->getMom(state);
    int charge = rep->getPDGCharge();

    // 创建Helix5参数
    createHelix(pos, mom, charge, helix5);

    //std::cout << "Helix5 parameters: d0=" << helix5.d0
    //          << ", phi0=" << helix5.phi0
    //          << ", kappa=" << helix5.kappa
    //          << ", z0=" << helix5.z0
    //          << ", tanl=" << helix5.tanl
    //          << ", pivot=(" << helix5.pivot.X() << ", " << helix5.pivot.Y() << ", " << helix5.pivot.Z() << ")"
    //          << std::endl;
}

void getHelix5Parameter(const genfit::Track *track, const genfit::RKTrackRep *rep, Helix5 &helix5)
{
    // 获取track参数
    if (!rep)
    {
        std::cerr << "Error: Track does not have a RKTrackRep representation." << std::endl;
        return;
    }

    int firstPoint = 0;
    // get first or last measured state on plane
    genfit::MeasuredStateOnPlane mop;
    try
    {
        mop = track->getFittedState(firstPoint, rep);
    }
    catch (genfit::Exception e)
    {
        std::cout << " GetNumPointsWithFittedInfo " << " no TrackPoint with fitted info " << std::endl;
        std::cout << e.what() << std::endl;
        return;
    }

    // get state
    TVector3 pos;
    TVector3 mom;
    TMatrixDSym cov;
    mop.getPosMomCov(pos, mom, cov);
    int charge = rep->getPDGCharge();

    createHelix(pos, mom, charge, helix5);

    // std::cout << "mom " << mom.X() << " " << mom.Y() << " " << mom.Z() << std::endl;
    // std::cout << "pos " << pos.X() << " " << pos.Y() << " " << pos.Z() << std::endl;
    // std::cout << "debug helix5 charge " << charge << std::endl;

    return;
}

void createTrackFromTrackCand(const TrackCand &trackCand, genfit::Track *&fTrack, bool debug)
{
    // trackrep for creating measurements
    int pdg = -211; // Pion+, positive charge
    if (trackCand.q > 0.5)
    {
        pdg = 211;
    }
    genfit::RKTrackRep *rep = new genfit::RKTrackRep(pdg);
    rep->setDebugLvl(debug);
    genfit::MeasuredStateOnPlane *state = new genfit::MeasuredStateOnPlane(rep);

    // Error matrix for the state
    TMatrixDSym covM(6);
    for (int i = 0; i < 6; ++i)
    {
        covM(i, i) = 100;
    }

    rep->setPosMomCov(*state, TVector3(trackCand.x, trackCand.y, trackCand.z), TVector3(trackCand.px, trackCand.py, trackCand.pz), covM);
    TVector3 pos = rep->getPos(*state);
    TVector3 mom = rep->getMom(*state);
    if (debug)
    {
        std::cout << "createTrackFromTrackCand pos " << pos.X() << " " << pos.Y() << " " << pos.Z() << std::endl;
        std::cout << "createTrackFromTrackCand mom " << mom.X() << " " << mom.Y() << " " << mom.Z() << std::endl;
    }

    fTrack = new genfit::Track(rep, pos, mom);
    if (debug)
    {
        std::cout << "createTrackFromTrackCand fTrack " << fTrack << std::endl;
    }
}

void createMeasurementsFromHits(const std::vector<Hit> &hits,
        genfit::Track *fTrack,
        std::map<int, TVector3> &endPoint1s,
        std::map<int, TVector3> &endPoint2s,
        bool debug)
{
    int iHit = 0;
    // 创建测量数据
    for (const auto &hit : hits)
    {
        TVector3 endPoint1 = endPoint1s[hit.id];
        TVector3 endPoint2 = endPoint2s[hit.id];
        if (debug)
        {
            std::cout << "Hit ID: " << hit.id << "\n";
            std::cout << "EndPoint1: (" << endPoint1.X() << ", " << endPoint1.Y() << ", " << endPoint1.Z() << ")\n";
            std::cout << "EndPoint2: (" << endPoint2.X() << ", " << endPoint2.Y() << ", " << endPoint2.Z() << ")\n";
        }

        // 创建测量点
        genfit::TrackPoint *trackPoint = new genfit::TrackPoint(fTrack);
        genfit::WireMeasurementNew *wireMeas = createWireMeasurement(hit, endPoint1, endPoint2, iHit, trackPoint, debug);
        trackPoint->addRawMeasurement(wireMeas);
        fTrack->insertPoint(trackPoint);

        iHit++;
    }

    if (debug)
    {
        std::cout << "... done creating measurements. " << hits.size() << " WireMeasurement created \n";
    }
}

genfit::WireMeasurementNew *createWireMeasurement(Hit hit, TVector3 endPoint1, TVector3 endPoint2, int iHit, genfit::TrackPoint *trackPoint, bool debug)
{
    int id = hit.id;
    double drift = hit.drift;
    double driftErr = hit.driftErr;
    if (debug)
    {
        std::cout << "gid " << id << " driftDistance " << drift << " driftDistanceError " << driftErr << std::endl;
    }

    // 创建测量点
    return new genfit::WireMeasurementNew(drift, driftErr, endPoint1, endPoint2, id, iHit, trackPoint);
}

int getInput(int argc, char *argv[], std::vector<Hit> &hits, TrackCand &trackCand, int debug)
{
    // Check if the number of arguments is sufficient
    // At least 6 track parameters + at least 1 hit parameter (2 values)
    if (argc < 8 || (argc - 7) % 2 != 0)
    {
        std::cerr << "Usage: " << argv[-1]
            << " px py pz x y z q"
            << " id0 drift1 driftErr1 [id2 drift2 driftErr2 ...]" << std::endl;
        std::cerr << "Example: " << argv[-1]
                  << " 0.0 0.5 3.0 0.1 0.2 0.0 1"
                  << " 0 0.1 2 0.2 3 0.15" << std::endl;
        exit(1);
    }

    try
    {
        if(debug){
            // Parse track parameters (first 6 parameters)
            std::cout << "argc " << argc << std::endl;
            std::cout << "argv[0] " << argv[0] << " argv[1] " << argv[1]
                << " argv[2] " << argv[2] << " argv[3] " << argv[3] << " argv[4] " << argv[4]
                << " argv[5] " << argv[5] << " argv[6] " << argv[6] << std::endl;
        }
        trackCand.px = std::stod(argv[1]);
        trackCand.py = std::stod(argv[2]);
        trackCand.pz = std::stod(argv[3]);
        trackCand.x = std::stod(argv[4]);
        trackCand.y = std::stod(argv[5]);
        trackCand.z = std::stod(argv[6]);
        trackCand.q = std::stod(argv[7]) > 0.5 ? 1 : -1;

        // Parse hit parameters (remaining parameters, grouped in pairs)
        int iHit = -1;
        for (int i = 8; i < argc; i += 3, iHit++)
        {

            Hit hit;
            hit.id = std::stoi(argv[i]);
            hit.drift = std::stod(argv[i+1]);
            hit.driftErr = std::stod(argv[i + 2]);
            hits.push_back(hit);
        }


        if(debug){
            // Print track parameters
            std::cout << "Track Parameters:\n";
            std::cout << "  px=" << trackCand.px << ", py=" << trackCand.py << ", pz=" << trackCand.pz << "\n";
            std::cout << "  x=" << trackCand.x << ", y=" << trackCand.y << ", z=" << trackCand.z << "\n";
            std::cout << "  q=" << trackCand.q << "\n";

            // Print hit data
            std::cout << "Hits:\n";
            for (const auto &hit : hits)
            {
                std::cout << "  id=" << hit.id << ", drift=" << hit.drift << ", driftErr=" << hit.driftErr << "\n";
            }
        }
    }
    catch (const std::exception &e)
    {
        std::cerr << "Error parsing arguments: " << e.what() << std::endl;
        exit(1);
    }

    return -1;
}
