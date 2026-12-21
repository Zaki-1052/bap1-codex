# discussion/astra-lab-meeting/build/panels.py
# Crop original PDF panels using coordinates in the 640 px review renders.
from pathlib import Path
from subprocess import run
from PIL import Image
import json
b=Path(__file__).resolve().parent
sources={"10":"synthesis/figures/position.pdf","11":"investigations/spatial/figures/paired_profiles.pdf","12":"synthesis/figures/gene_scale.pdf","13":"synthesis/figures/contact_choice.pdf","14":"reviews/synthesis_region_check/results/profiles.pdf","15":"reviews/synthesis_maturation/figures/normal_gap.pdf","16":"investigations/state_mixture/figures/opposite.pdf","17":"investigations/rna/figures/rna_developmental_alignment.pdf","18":"investigations/rna/figures/candidate_genotype_forest.pdf","19":"investigations/noncg/figures/readout.pdf","20":"investigations/noncg/figures/motif.pdf","21":"investigations/evoc_strands/figures/chemistry.pdf","22":"investigations/kinetics/figures/paths.pdf","23":"reviews/opus_audit/norm_compare/figures/norm_compare.pdf","24":"reviews/audit_methylation/figures/denominator_corrections.pdf","25":"reviews/final/coordinates/equivalence.pdf","26":"reviews/final/coordinates/peak_changes.pdf","27":"reviews/final/histone/fixed_regions.pdf","28":"reviews/final/rna/rna_comparison.pdf","29":"reviews/histone_overlap/figures/adult.pdf","30":"reviews/opus_audit/meth_result4/figures/result4_audit.pdf","31":"reviews/opus_audit/meth_result5/results/meth_result5_summary.pdf","32":"investigations/evoc_support/figures/patches.pdf","33":"reviews/audit_contacts/loops/comparison.pdf","34":"investigations/long_genes/figures/relative.pdf","01":"synthesis/figures/scale_contrast.pdf","02":"synthesis/figures/gene_chemistry.pdf","03":"investigations/ub_composition/figures/ub_composition_main.pdf","04":"reviews/synthesis_activity/figures/curves.pdf","05":"investigations/ub_composition/sensitivity/figures/distance_profile.pdf","06":"investigations/polycomb/figures/joint.pdf","07":"investigations/polycomb/figures/timing_raw.pdf","08":"investigations/polycomb/figures/three_marks.pdf","09":"reviews/synthesis_contacts/figures/preference.pdf"}
regions={
 'opener':('01',21,79,295,264),
 'fifths':('01',328,79,619,264),
 'peaks':('02',18,81,305,299),
 'region':('14',18,80,635,373),
 'partner':('13',20,58,390,374),
 'early':('04',335,49,630,208),
 'distant':('09',12,54,626,241),
 'core':('10',16,80,311,293),
 'activity':('10',327,80,621,293),
 'normal':('15',6,78,366,309),
 'gst':('19',29,74,307,238),
 'hist':('03',47,16,342,201.6),
 'rna':('08',8,67,327,256),
 'counts':('28',7,60,633,214),
}
# Keep the complete partner schematic, including its right-hand caption, separately.
regions['partner']=('13',15,137,393,349)
regions['key']=('13',18,354,252,375)
regions['geometry']=('13',24,64,347,125)
out={}
for k,(i,*box) in regions.items():
    p=b/'plots'/('large'+i)
    if not p.with_suffix('.png').exists():
        run(['pdftocairo','-png','-singlefile','-scale-to','3840',b.parents[2]/'research'/sources[i],p],check=True)
    im=Image.open(p.with_suffix('.png')).crop(tuple(round(v*6) for v in box))
    im.save(b/'plots'/(k+'.png'))
    out[k]=[sources[i], im.width/im.height]
(b/'panels.json').write_text(json.dumps(out,indent=2))

