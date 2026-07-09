"""Data loading utilities for BonFIRE files."""

import numpy as np
import json
import logging
from pathlib import Path
from typing import Tuple, Dict, Any, Optional
import re

logger = logging.getLogger(__name__)


def load_bonfire_data(filepath: str) -> Tuple[np.ndarray, list, Dict, Any, Any, np.ndarray]:
    """
    Load BonFIRE data from file.
    
    Automatically detects file type (.txt, .raw, .tif) and loads accordingly.
    
    Parameters
    ----------
    filepath : str
        Path to BonFIRE data file
    
    Returns
    -------
    T : ndarray
        Time delay array
    signal : list of ndarray
        Signal data for each channel
    info : dict
        Metadata/information about the file
    data : dict
        Raw data dictionary
    sigsds : ndarray or None
        Signal standard deviations
    delay_pos : ndarray
        Delay stage position values
    """
    filepath = Path(filepath)
    
    if not filepath.exists():
        raise FileNotFoundError(f"File not found: {filepath}")
    
    if filepath.suffix.lower() == '.txt':
        return load_txt(str(filepath))
    elif filepath.suffix.lower() in ['.tif', '.tiff']:
        return load_tiff(str(filepath))
    elif filepath.suffix.lower() == '.raw':
        return load_raw(str(filepath))
    else:
        raise ValueError(f"Unsupported file format: {filepath.suffix}")


def load_txt(filepath: str) -> Tuple[np.ndarray, list, Dict, Any, Any, np.ndarray]:
    """
    Load BonFIRE data from text file.
    
    Text files typically contain:
    - Header with metadata
    - Columns of time delay, signal, and possibly additional data
    """
    filepath = Path(filepath)
    logger.info(f"Loading TXT file: {filepath.name}")
    
    info = {'filename': filepath.name, 'format': 'txt'}
    data = {}
    
    try:
        # Try to read header
        with open(filepath, 'r') as f:
            header_lines = []
            for line in f:
                if line.startswith('%') or line.startswith('#'):
                    header_lines.append(line.strip())
                else:
                    break
            
            # Parse header for metadata
            for line in header_lines:
                if ':' in line:
                    key, value = line.split(':', 1)
                    key = key.strip().lstrip('%# ')
                    info[key] = value.strip()
        
        # Load data columns
        raw_data = np.loadtxt(filepath, comments=['%', '#'])
        
        if raw_data.ndim == 1:
            raw_data = raw_data.reshape(-1, 1)
        
        # Parse columns
        # Typically: time_delay | signal_ch1 | signal_ch2 | ...
        T = raw_data[:, 0]
        
        if raw_data.shape[1] > 1:
            signal = [raw_data[:, i] for i in range(1, raw_data.shape[1])]
        else:
            signal = [raw_data[:, 0]]
        
        delay_pos = T.copy()
        sigsds = None
        
        return T, signal, info, data, sigsds, delay_pos
    
    except Exception as e:
        logger.error(f"Error loading TXT file: {e}")
        raise


def load_raw(filepath: str) -> Tuple[np.ndarray, list, Dict, Any, Any, np.ndarray]:
    """
    Load BonFIRE data from raw binary file.
    
    Raw files typically contain binary spectroscopic image data.
    """
    filepath = Path(filepath)
    logger.info(f"Loading RAW file: {filepath.name}")
    
    info = {'filename': filepath.name, 'format': 'raw'}
    data = {}
    
    try:
        # Try to load as float32 array
        raw_array = np.fromfile(filepath, dtype=np.float32)
        
        # Try to detect image dimensions from file size
        # Assuming square images or common aspect ratios
        array_len = len(raw_array)
        
        # Look for metadata file
        meta_file = filepath.with_suffix('.json')
        if meta_file.exists():
            with open(meta_file, 'r') as f:
                meta_data = json.load(f)
                info.update(meta_data)
                if 'shape' in meta_data:
                    shape = meta_data['shape']
                else:
                    shape = (int(np.sqrt(array_len)), int(np.sqrt(array_len)))
        else:
            # Try common image sizes
            possible_size = int(np.sqrt(array_len))
            if possible_size ** 2 == array_len:
                shape = (possible_size, possible_size)
            else:
                # Default to 1D array
                shape = (array_len,)
        
        raw_array = raw_array.reshape(shape)
        
        # Extract time delay and signal
        if raw_array.ndim == 1:
            T = np.arange(len(raw_array))
            signal = [raw_array]
            delay_pos = T
        elif raw_array.ndim == 2:
            T = np.arange(raw_array.shape[0])
            signal = [raw_array[:, i] for i in range(raw_array.shape[1])]
            delay_pos = T
        else:
            # 3D array (common for 2D spectroscopy)
            T = np.arange(raw_array.shape[0])
            signal = [raw_array[:, i, j] for i in range(raw_array.shape[1]) 
                     for j in range(raw_array.shape[2])]
            delay_pos = T
        
        sigsds = None
        
        return T, signal, info, raw_array, sigsds, delay_pos
    
    except Exception as e:
        logger.error(f"Error loading RAW file: {e}")
        raise


def load_tiff(filepath: str) -> Tuple[np.ndarray, list, Dict, Any, Any, np.ndarray]:
    """
    Load BonFIRE data from TIFF file.
    
    TIFF files typically contain 2D spectroscopic images.
    """
    filepath = Path(filepath)
    logger.info(f"Loading TIFF file: {filepath.name}")
    
    info = {'filename': filepath.name, 'format': 'tif'}
    
    try:
        from PIL import Image
        
        # Load TIFF file
        img = Image.open(filepath)
        
        # Convert to numpy array
        data_array = np.array(img)
        
        # Extract metadata
        if hasattr(img, 'tag_v2'):
            info.update(img.tag_v2.as_dict())
        
        # Parse filename for metadata
        filename = filepath.stem
        _parse_filename_metadata(filename, info)
        
        # Handle multi-frame TIFF
        if hasattr(img, 'n_frames') and img.n_frames > 1:
            data_array = np.array([np.array(img.seek(i) or img) for i in range(img.n_frames)])
        
        # Extract time delay and signal
        if data_array.ndim == 1:
            T = np.arange(len(data_array))
            signal = [data_array]
            delay_pos = T
        elif data_array.ndim == 2:
            T = np.arange(data_array.shape[0])
            signal = [data_array[i, :].flatten() for i in range(data_array.shape[0])]
            delay_pos = T
        else:
            # 3D or higher
            T = np.arange(data_array.shape[0])
            signal = [data_array[i, ...].flatten() for i in range(data_array.shape[0])]
            delay_pos = T
        
        sigsds = None
        
        return T, signal, info, data_array, sigsds, delay_pos
    
    except ImportError:
        logger.error("PIL/Pillow not installed. Install with: pip install Pillow")
        raise
    except Exception as e:
        logger.error(f"Error loading TIFF file: {e}")
        raise


def load_metadata(filepath: str) -> Dict[str, Any]:
    """
    Load metadata from BonFIRE data file.
    
    Looks for companion metadata files (.json, .yaml) or parses from filename.
    """
    filepath = Path(filepath)
    
    metadata = {'filename': filepath.name}
    
    # Try to find metadata files
    possible_meta_files = [
        filepath.with_suffix('.json'),
        filepath.with_suffix('.yaml'),
        filepath.with_suffix('.yml'),
        filepath.with_name(filepath.stem + '_info.json'),
    ]
    
    for meta_file in possible_meta_files:
        if meta_file.exists():
            try:
                if meta_file.suffix.lower() == '.json':
                    with open(meta_file, 'r') as f:
                        metadata.update(json.load(f))
                else:
                    # YAML loading
                    import yaml
                    with open(meta_file, 'r') as f:
                        metadata.update(yaml.safe_load(f))
                logger.info(f"Loaded metadata from {meta_file.name}")
                return metadata
            except Exception as e:
                logger.warning(f"Error loading metadata file {meta_file}: {e}")
    
    # Try to parse from filename
    _parse_filename_metadata(filepath.stem, metadata)
    
    return metadata


def _parse_filename_metadata(filename: str, info_dict: Dict) -> None:
    """
    Extract metadata from BonFIRE filename conventions.
    
    Handles several naming conventions:
    - [probeWL]-[IRpower]-[pumpWL]-[ND]-[PMTgain]-...
    - [size]_[idler]_[DFG]_[power]_[channel]
    - [IRWN]_[probeWL]_[etc]
    """
    # Remove file extension if present
    name = filename.split('.')[0] if '.' in filename else filename
    
    # Try to extract probe wavelength
    probe_match = re.search(r'(\d{3,4})nm', name)
    if probe_match:
        info_dict['probe_wavelength'] = float(probe_match.group(1))
    
    # Try to extract IR wavenumber
    ir_match = re.search(r'(\d{3,4})cm', name)
    if ir_match:
        info_dict['ir_wavenumber'] = float(ir_match.group(1))
    
    # Try to extract power
    power_match = re.search(r'(\d+\.?\d*)mW', name)
    if power_match:
        info_dict['power_mw'] = float(power_match.group(1))
    
    # Extract FOV if present
    if 'FOV' in name or 'fov' in name:
        info_dict['data_type'] = 'image'
        fov_match = re.search(r'FOV_?(\d+)x(\d+)', name, re.IGNORECASE)
        if fov_match:
            info_dict['fov_x'] = int(fov_match.group(1))
            info_dict['fov_y'] = int(fov_match.group(2))
    else:
        info_dict['data_type'] = 'solution'


if __name__ == '__main__':
    # Example usage
    logging.basicConfig(level=logging.INFO)
    
    # Test with a sample file (if available)
    # T, signal, info, data, sigsds, delay_pos = load_bonfire_data('sample.txt')
    # print(f"Loaded data with {len(signal)} channels")
    # print(f"Time points: {len(T)}")
    # print(f"Metadata: {info}")
