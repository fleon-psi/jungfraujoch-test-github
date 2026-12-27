# Detector


## Properties

Name | Type | Description | Notes
------------ | ------------- | ------------- | -------------
**description** | **str** |  | 
**serial_number** | **str** |  | [optional] [default to 'Unknown']
**type** | [**DetectorType**](DetectorType.md) |  | [optional] 
**high_voltage_v** | **int** |  | [optional] [default to 0]
**udp_interface_count** | **int** |  | [optional] [default to 1]
**module_sync** | **bool** | Use one module (&#x60;master_module&#x60;) as master for timing. Only applies to JUNGFRAU detector (this cannot be turned off for EIGER). | [optional] [default to True]
**master_module** | **int** | Index of the module that acts as timing master when &#x60;module_sync&#x60; is enabled; must be below the number of modules. Only applies to JUNGFRAU detector.  | [optional] [default to 0]
**sls_detector_version** | **int** | Major version of slsDetectorPackage used to control the detector; must be the version of the detector server running on the modules. Only applies to PSI JUNGFRAU and EIGER detectors.  | [optional] [default to 9]
**sensor_thickness_um** | **float** |  | [optional] [default to 320]
**readout_time_ns** | **int** | Minimum difference between frame time and count time in nanoseconds Defaults are 3&#39;000 ns for EIGER and 20&#39;000 ns for JUNGFRAU  | [optional] 
**min_count_time_ns** | **int** | Minimum count time available for the detector. | [optional] 
**min_frame_time_ns** | **int** | Minimum frame time available for the detector. | [optional] 
**calibration_file** | **List[str]** | Can be empty for all detectors - default calibration used. For JUNGFRAU: list of gain files, one entry per module. For EIGER: one directory (with detector settings) or list of trim bit files, one entry per half-module.  | [optional] 
**trim_energies_e_v** | **List[int]** | List of energies at which trimming calibration is provided. Only needed for PSI EIGER and compulsory in this case  | [optional] 
**hostname** | **List[str]** | Hostnames of the detector modules: one entry per module for JUNGFRAU, two per module for EIGER (one per half-module). Either empty or the full list.  | [optional] 
**sensor_material** | **str** |  | [optional] [default to 'Si']
**tx_delay** | **List[int]** |  | [optional] 
**base_data_ipv4_address** | **str** |  | [optional] 
**standard_geometry** | [**StandardDetectorGeometry**](StandardDetectorGeometry.md) |  | [optional] 
**custom_geometry** | [**List[DetectorModule]**](DetectorModule.md) |  | [optional] 
**roi_mode** | **str** | ROI setting for DECTRIS detectors | [optional] [default to '']
**mirror_y** | **bool** | Mirror detector in Y direction to account for MX convention of (0,0) point in top left corner | [optional] [default to True]
**temp_thresold_deg_c** | **int** | Temperature threshold for JUNGFRAU detector modules | [optional] [default to 55]
**default_settings** | [**DetectorSettings**](DetectorSettings.md) |  | [optional] 

## Example

```python
from jfjoch_client.models.detector import Detector

# TODO update the JSON string below
json = "{}"
# create an instance of Detector from a JSON string
detector_instance = Detector.from_json(json)
# print the JSON string representation of the object
print(Detector.to_json())

# convert the object into a dict
detector_dict = detector_instance.to_dict()
# create an instance of Detector from a dict
detector_from_dict = Detector.from_dict(detector_dict)
```
[[Back to Model list]](../README.md#documentation-for-models) [[Back to API list]](../README.md#documentation-for-api-endpoints) [[Back to README]](../README.md)


