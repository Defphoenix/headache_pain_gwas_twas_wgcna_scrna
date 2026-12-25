# Fig. 6 Visium hires backgrounds

Official 10x mouse brain Visium hires H&E images and scalefactors for the three Fig. 6 slices. Full-resolution images and SpaGCN h5ad objects are not stored here.

- `Sagittal_Anterior_tissue_hires_image.png` and `Sagittal_Anterior_scalefactors_json.json`
- `Sagittal_Posterior_tissue_hires_image.png` and `Sagittal_Posterior_scalefactors_json.json`
- `Adult_Coronal_tissue_hires_image.png` and `Adult_Coronal_scalefactors_json.json`

The archived SpaGCN domain tables already store `x_img = pxl_col_in_fullres * tissue_hires_scalef` and `y_img = pxl_row_in_fullres * tissue_hires_scalef`. Those coordinates are hires pixel positions for the PNG files in this directory. They do not need a second scale multiply, and the y axis is not flipped.

`domain_top15_markers_coronal.csv` lists the top 15 Wilcoxon markers for Adult_Coronal domains D0–D9. The stored coronal h5ad counts were library-size normalized to 10,000 and log1p-transformed before ranking, matching the cached-h5ad marker path used for the sagittal slices.
