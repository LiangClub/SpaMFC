"""
Spatial Neighborhood Feature Extraction Module

Users can choose whether to use spatial features via configuration:
- config.use_spatial = True/False

Features extracted:
- Neighborhood cell type composition (weighted by distance)
- Edge detection (whether cell is at tumor edge)
- Distance to tumor center
"""

import numpy as np
import pandas as pd
from sklearn.neighbors import KDTree
from sklearn.preprocessing import MinMaxScaler
from typing import Optional, List
import warnings

try:
    import scanpy as sc
except ImportError:
    warnings.warn("scanpy not installed, some functions may not work")


class SpatialFeatureExtractor:
    """Spatial neighborhood feature extractor"""
    
    def __init__(self, config):
        """
        Initialize spatial feature extractor
        
        Parameters:
            config: FeatureConfig object containing spatial feature settings
        """
        self.config = config
        self.radius = config.radius
        self.k_neighbors = config.k_neighbors
        self.use = config.use
    
    def extract(
        self,
        adata,
        target_cells: List[str],
        target_indices: List[int],
        celltype_col: str,
        global_cell_types: List[str],
        spatial_key: str = "spatial"
    ) -> Optional[pd.DataFrame]:
        """
        Extract spatial neighborhood features
        
        Parameters:
            adata: AnnData object
            target_cells: List of target cell names
            target_indices: List of target cell integer indices
            celltype_col: Column name for cell type annotation
            global_cell_types: List of all cell types in the dataset
            spatial_key: Key for spatial coordinates in adata.obsm
        
        Returns:
            DataFrame of spatial features, or None if use=False
        """
        if not self.use:
            return None
        
        if spatial_key not in adata.obsm:
            raise ValueError(f"Spatial coordinates not found in adata.obsm['{spatial_key}']")
        
        coords = np.array(adata.obsm[spatial_key], dtype=np.float64)
        
        if len(target_cells) == 0:
            warnings.warn("No target cells provided")
            return None
        
        tree = KDTree(coords)
        sigma = self.radius / 2
        
        target_coords = coords[target_indices]
        
        if len(target_coords) == 0:
            warnings.warn("No target cells found in adata")
            return None
        
        tumor_center = target_coords.mean(axis=0)
        
        cell_center_dist = np.linalg.norm(target_coords - tumor_center, axis=1)
        if len(cell_center_dist) > 0 and cell_center_dist.max() > 0:
            cell_center_dist = MinMaxScaler().fit_transform(
                cell_center_dist.reshape(-1, 1)
            ).flatten()
        else:
            cell_center_dist = np.zeros(len(target_coords))
        
        # Vectorize cell-type neighborhood composition: build a 1-D integer code array
        # once and use np.bincount per target cell instead of pandas Series/groupby
        # plus repeated obs.iloc lookups in the hot loop.
        ct_labels = adata.obs[celltype_col].astype(str)
        ct_categories = pd.Index(global_cell_types.astype(str)) if hasattr(global_cell_types, 'astype') else pd.Index([str(ct) for ct in global_cell_types])
        ct_codes = pd.Categorical(ct_labels, categories=ct_categories).codes
        n_types = len(ct_categories)
        k = min(self.k_neighbors, len(coords))
        sigma_inv_2 = 1.0 / (2.0 * sigma * sigma)
        all_types_vec = np.concatenate([
            np.arange(n_types, dtype=np.int64),
            np.array([n_types, n_types + 1], dtype=np.int64)
        ])

        env_rows = []
        processed_cells = []
        for idx, (cell, cell_idx) in enumerate(zip(target_cells, target_indices)):
            distances, neighbor_indices = tree.query(
                coords[cell_idx].reshape(1, -1), k=k
            )
            distances = distances[0]
            neighbor_indices = neighbor_indices[0]

            if distances.max() > 0:
                weights = np.exp(-(distances ** 2) * sigma_inv_2)
                wsum = weights.sum()
                if wsum > 0:
                    weights /= wsum
                else:
                    weights = np.full(k, 1.0 / k)
            else:
                weights = np.full(k, 1.0 / k)

            neighbor_codes = ct_codes[neighbor_indices]
            type_weights = np.bincount(neighbor_codes, weights=weights, minlength=n_types)

            env_vec = np.zeros(n_types + 2, dtype=np.float64)
            env_vec[:n_types] = type_weights[:n_types]
            env_vec[n_types] = 1.0 if np.any(neighbor_codes != ct_codes[cell_idx]) else 0.0
            env_vec[n_types + 1] = cell_center_dist[idx]

            env_rows.append(env_vec)
            processed_cells.append(cell)

        if len(env_rows) == 0:
            return None
        
        env_df = pd.DataFrame(
            np.vstack(env_rows),
            index=processed_cells,
            columns=list(ct_categories) + ["is_edge", "distance_to_center"]
        ).fillna(0.0)
        
        return env_df
    
    def extract_per_sample(
        self,
        adata,
        target_cells: List[str],
        target_indices: List[int],
        celltype_col: str,
        sample_col: str,
        spatial_key: str = "spatial"
    ) -> Optional[pd.DataFrame]:
        """
        Extract spatial features per sample (to avoid cross-sample interference)
        
        Parameters:
            adata: AnnData object
            target_cells: List of target cell names
            target_indices: List of target cell integer indices
            celltype_col: Column name for cell type annotation
            sample_col: Column name for sample ID
            spatial_key: Key for spatial coordinates
        
        Returns:
            DataFrame of spatial features
        """
        if not self.use:
            return None
        
        global_cell_types = adata.obs[celltype_col].unique().tolist()
        
        all_features = []
        
        sample_values = adata.obs.iloc[target_indices][sample_col]
        samples = sample_values.unique()
        
        for sample in samples:
            sample_cells_idx = np.where(sample_values.values == sample)[0]
            sample_cells = [target_cells[i] for i in sample_cells_idx]
            sample_cell_indices = [target_indices[i] for i in sample_cells_idx]
            
            if len(sample_cells) == 0:
                continue
            
            sample_features = self.extract(
                adata,
                sample_cells,
                sample_cell_indices,
                celltype_col,
                global_cell_types,
                spatial_key
            )
            
            if sample_features is not None:
                all_features.append(sample_features)
        
        if len(all_features) == 0:
            return None
        
        return pd.concat(all_features, axis=0)
    
    def get_feature_names(self, global_cell_types: List[str]) -> List[str]:
        """Get names of spatial features"""
        return list(global_cell_types) + ["is_edge", "distance_to_center"]