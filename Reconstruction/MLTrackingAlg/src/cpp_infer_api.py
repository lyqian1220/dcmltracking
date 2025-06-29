import torch
import numpy as np
from torch_geometric.data import Data
from cat_finder.evaluation import inference
from cat_finder.evaluation.gnn_evaluation import Evaluation

def run_direct_inference(model_path, node_features, edge_index, batch, gid, driftDist, driftDistErr, t_beta=0.7, t_distance=1.0):
    if edge_index is None:
        edge_index = torch.empty((2, 0), dtype=torch.long)
    elif not torch.is_tensor(edge_index):
        edge_index = torch.tensor(edge_index, dtype=torch.long)

    nHits = node_features.shape[0]
    nTruthFeatures = 27  #  truth features

    # 1.  y 
    fake_y = torch.zeros((nHits, nTruthFeatures), dtype=torch.float32)
    # 2.  Data， fake_y
    data = Data(
        x=torch.tensor(node_features, dtype=torch.float32),
        edge_index=edge_index,
        batch=torch.tensor(batch, dtype=torch.long),
        y=fake_y
    )
    eval = Evaluation(outputdir=model_path, model="best_model")
    eval.net.eval()
    with torch.no_grad():
        output = eval.net(data.x, data.batch)

    # 1. Encapsulate the inference result with InfDicts
    inf = inference.InfDicts(data, output)
    inf_dict = inf.get_infdict(coord_dim=eval.config["model"]["coord_dim"])

    # 2. Obtain the cluster center  using get_betamask
    beta_mask = inf.get_betamask(t_beta, t_distance).cpu().numpy()  # shape: [B, nHits]
    assert beta_mask.shape[0] == 1
    beta_mask = beta_mask[0]
    nHits = node_features.shape[0]

    # 3. Find the cluster center index
    center_indices = np.where(beta_mask)[0]
    if len(center_indices) == 0:
        return np.zeros((0, 12), dtype=np.float32)

    # 4. Assign the nearest clustering center (track seed) to each hit
    ccoords = inf_dict["p_ccoords"][0][center_indices].cpu().numpy()  # [nTrack, coord_dim]
    all_ccoords = inf_dict["p_ccoords"][0].cpu().numpy()  # [nHits, coord_dim]
    hit_to_track = np.zeros(nHits, dtype=np.int32) - 1
    for i in range(nHits):
        dists = np.linalg.norm(all_ccoords[i] - ccoords, axis=1)
        hit_to_track[i] = int(center_indices[np.argmin(dists)])

    # 5. recTrackId is renumbered as 0,1,2,...
    unique_centers = np.unique(hit_to_track)
    center_id_map = {old: new for new, old in enumerate(unique_centers)}
    recTrackId = np.array([center_id_map[x] for x in hit_to_track])

    # 6. Assemble the output
    gid = np.array(gid)
    driftDist = np.array(driftDist)
    driftDistErr = np.array(driftDistErr)
    posZ = np.zeros_like(gid)  # Assuming posZ is not provided, initialize with zeros
    p_pred = inf_dict["p_prediction"][0].cpu().numpy()  # [nHits, 7]
    momX, momY, momZ, posX, posY, posZ_pred, charge = [p_pred[:, i] for i in range(7)]

    result = np.stack([
        gid, driftDist, driftDistErr, posZ, recTrackId,
        momX, momY, momZ, posX, posY, posZ_pred, charge
    ], axis=1).astype(np.float32)

    return result


