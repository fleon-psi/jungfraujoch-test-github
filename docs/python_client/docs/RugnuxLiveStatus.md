# RugnuxLiveStatus

Live rugnux processing of the last collection; kept until the next collection starts, `POST /rugnux/clear` or `POST /initialize`. Times are taken when the image puller received a message, and are in seconds since the first image (before it arrives, since now). The frame rate is `(images_received - 1) / last_image_s`. 

## Properties

Name | Type | Description | Notes
------------ | ------------- | ------------- | -------------
**state** | **str** |  | 
**placed_model** | **bool** | The run placed the model: it can be fetched from &#x60;/rugnux/model.cif&#x60; and its maps from &#x60;/rugnux/map.ccp4&#x60;.  | 
**refined_model** | **bool** | The run refined the placed model: &#x60;/rugnux/model.cif&#x60; and &#x60;/rugnux/map.ccp4&#x60; serve the refined model and its maps unless asked for &#x60;stage&#x3D;placed&#x60;.  | 
**anomalous_map** | **bool** | The merge kept the Bijvoet pairs, so with the placed model there is an anomalous difference map (&#x60;/rugnux/map.ccp4?type&#x3D;anom&#x60;).  | 
**anomalous_signal** | **bool** | The merged data carry usable anomalous signal (the summary&#39;s \&quot;Anomalous\&quot; row says so) | 
**model** | [**RugnuxLiveModel**](RugnuxLiveModel.md) |  | [optional] 
**stills** | [**RugnuxLiveStills**](RugnuxLiveStills.md) |  | [optional] 
**shells_merge** | **str** | Which merge &#x60;shells&#x60; are of - \&quot;the collection\&quot;, or on serial data a provisional merge such as \&quot;50% of the images (provisional)\&quot;; absent until there is a merge  | [optional] 
**shells** | [**List[RugnuxLiveShell]**](RugnuxLiveShell.md) | Merging statistics by resolution shell of the latest merge, coarse to fine, as the shell table of &#x60;_report.txt&#x60;. Rotation: once the collection is scaled and merged (before the model work), again at the end; serial: at each provisional merge and at the end. &#x60;overall&#x60; is the same table&#39;s \&quot;Overall\&quot; row (whole-merge completeness, multiplicity, I/sigma, CC1/2, R_meas or R_split, CCref, and the R-free of the final model - refined where rugnux refined it, as &#x60;model.refinement.r_free&#x60;, else as placed, as &#x60;model.r_free&#x60;), present with &#x60;shells&#x60;.  | [optional] 
**overall** | [**RugnuxLiveShell**](RugnuxLiveShell.md) |  | [optional] 
**frame_scales** | **List[float]** | Rotation, once the run is over: the per-image scale factor of the merge, one entry per image of the collection in its order, 0 where the image got none (not indexed, or rejected). Absent on serial data and until there is a merge.  | [optional] 
**frame_ranges** | [**List[RugnuxLiveFrameRange]**](RugnuxLiveFrameRange.md) | Rotation, once the run is over: the stretches of the sweep the merge downgraded or rejected, in order; every image outside them is merged at its own weight. Absent on serial data and until there is a merge; empty where the whole sweep was merged.  | [optional] 
**space_group** | **str** | Space group of the result (the summary&#39;s \&quot;Space group\&quot; row); absent until the collection is scaled and merged | [optional] 
**d_min** | **float** | High-resolution limit of the merge, in Angstrom; absent until the collection is scaled and merged, or without a merge | [optional] 
**resolution_fit** | **float** | Where the CC1/2 fall-off is fitted, in Angstrom: the resolution to quote. The written range (&#x60;d_min&#x60;) deliberately reaches one shell beyond it. Absent without a fit (a serial merge&#39;s &#x60;d_min&#x60; is the fit itself).  | [optional] 
**isa** | **float** | ISa of the error model; absent until the collection is scaled and merged, or where it was not determined | [optional] 
**probe** | **str** | Answer of the early lattice probe on the first 60 degrees; empty until it answers, and the run&#39;s own lattice once the run has indexed | 
**probe_s** | **float** | When the probe answered (or the run indexed), since the first image | [optional] 
**start_to_first_image_s** | **float** | From the START message to the first image; set once the first image arrives | [optional] 
**message** | **str** | Why the run failed or was skipped | 
**images_expected** | **int** |  | 
**expected_collection_s** | **float** | How long the collection is set up to take - images_expected times the image time; absent if not known | [optional] 
**images_received** | **int** |  | 
**elapsed_s** | **float** |  | 
**step_progress** | **float** | Fraction of the current pass&#39;s images | [optional] 
**steps** | [**List[RugnuxLiveStep]**](RugnuxLiveStep.md) |  | 
**last_image_s** | **float** | When the last image arrived, since the first image; set once the collection is over | [optional] 
**cut** | **str** | Empty, or why the analysis was cut: &#x60;deadline&#x60; (&#x60;deadline_s&#x60; after the last image) or &#x60;cancel&#x60; (&#x60;POST /cancel&#x60;). The end message then carried what was established at the cut.  | [optional] 
**cut_s** | **float** | When the analysis was cut, since the first image | [optional] 
**last_image_to_written_s** | **float** | From the last image received to all results written | [optional] 
**verdict** | **str** | OK, WARNINGS, UNUSABLE, FAILED or CANCELLED; empty until the run is over | 
**verdict_text** | **str** |  | 
**summary** | [**List[RugnuxSummaryRow]**](RugnuxSummaryRow.md) |  | 
**warnings** | **List[str]** |  | 
**triage** | [**List[RugnuxTriageItem]**](RugnuxTriageItem.md) | The pathology checklist of the report, in its order. Rotation: once the run is over; serial: at each provisional merge and at the end. Absent until there is one.  | [optional] 

## Example

```python
from jfjoch_client.models.rugnux_live_status import RugnuxLiveStatus

# TODO update the JSON string below
json = "{}"
# create an instance of RugnuxLiveStatus from a JSON string
rugnux_live_status_instance = RugnuxLiveStatus.from_json(json)
# print the JSON string representation of the object
print(RugnuxLiveStatus.to_json())

# convert the object into a dict
rugnux_live_status_dict = rugnux_live_status_instance.to_dict()
# create an instance of RugnuxLiveStatus from a dict
rugnux_live_status_from_dict = RugnuxLiveStatus.from_dict(rugnux_live_status_dict)
```
[[Back to Model list]](../README.md#documentation-for-models) [[Back to API list]](../README.md#documentation-for-api-endpoints) [[Back to README]](../README.md)


