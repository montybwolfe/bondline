# 3D models (SDF files) for the Claude Science page:
# "Give me a 3D model of strychnine."
# "Show me butane anti, gauche, eclipsed and fully eclipsed as 3D models."
# "And methylcyclohexane with the methyl axial, then equatorial."
# sdf() embeds many conformers, MMFF94-optimises them and keeps the lowest-energy one that has the asked-for
# conformation; the energy is in the file's MMFF94_energy_kcal_mol field.
from bondline import *
smi = "C1CN2CC3=CCO[C@H]4CC(=O)N5[C@H]6[C@H]4[C@H]3C[C@H]2[C@@]61C7=CC=CC=C75"   # PubChem CID 441071
print(from_smiles(smi).sdf("strychnine.sdf", name="strychnine"))
for conf in ("anti", "gauche", "eclipsed", "fully eclipsed"):
    b = from_smiles("CCCC"); print(b.sdf(f"butane-{conf.replace(' ', '-')}.sdf", name=f"butane, {conf}", dihedral=((b[1], b[2]), conf)))
for pos in ("axial", "equatorial"):
    m = from_smiles("CC1CCCCC1"); print(m.sdf(f"methylcyclohexane-{pos}.sdf", name=f"methylcyclohexane, Me {pos}", **{pos: [m[1]]}))
