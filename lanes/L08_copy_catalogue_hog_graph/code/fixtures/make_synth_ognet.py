"""Synthetic fixture of the orthogroup-relationship network (addendum 5). Deterministic (seed 20261129), invented sequences only.
`build()` returns everything in memory (no file is written: the cases are small).

Planted cases (POS- / NEG-):
  OG1   main group, architecture [PFA]: lineage P in every species (Gar x2, Mac, Fix_fus, Fix_apu, Dis_a, Dis_b, Far_c, Out_d) and an
        ANCIENT PARALOGOUS lineage Q that exists only in the distant species (lost in the Gar / Mac clade). Out_d also carries four
        species-specific copies of P (E1-E4).                       POS- Q must survive the reduction; NEG- 'nearest per species' drops it
  OG2   two members (Gar, Mac) of lineage P that the orthogroup run separated                    POS- merge proposal OG1 + OG2
  OG3   two unrelated architectures under one orthogroup id ([PFB-PFC] x3 and [PFD] x3)         POS- split by architecture
  OG4   [PFX-PFA] proteins whose PFA domain shares no k-mer signal with OG1                      POS- domain-level-only relationship, kept and flagged
  OG5   long multi-domain proteins [PFZ-PFA-PFA-PFA] in Gar and Mac                              POS- domain sequences only (no whole-protein tree)
  gMiss full-length unassigned Gar copy of lineage P, same locus and architecture as OG1         POS- missing member recovered
  gFrag first 90 residues of a P copy, unassigned                                                NEG- fragment: candidate, never forced into a tree
  gRand unrelated unassigned candidate                                                           NEG- rejected
  NEG-  40 random proteins (the null of the similarity floor), never part of the network
"""
import random

AA = "ACDEFGHIKLMNPQRSTVWY"
SPECIES = ["Fix_gar", "Fix_mac", "Fix_fus", "Fix_apu", "Dis_a", "Dis_b", "Far_c", "Out_d"]
TIER = {"Fix_gar": "A", "Fix_mac": "A", "Fix_fus": "B", "Fix_apu": "B"}
OLD_TREE = "(((G1,g2x)90/99,(M1,m2x)85/97)95/100,(F1,A1)99/100,(((Da_P,Db_P)99/100,(Fc_P,Od_P)90/98)92/99,((Da_Q,Db_Q)99/100,(Fc_Q,Od_Q)91/97)96/100)88/96);"


def build(seed=20261129):
    rng = random.Random(seed)
    rnd = lambda n: "".join(rng.choice(AA) for _ in range(n))
    def mut(s, rate):
        return "".join(rng.choice(AA) if rng.random() < rate else c for c in s)
    seqs = []; dom = {}
    def add(sid, species, og, seq, state="supported", hits=None, locus="", rank=None, hog=""):
        cat = species in ("Fix_gar", "Fix_mac")
        seqs.append(dict(seq_id=sid, species=species, catalogue=cat, hap={"Fix_gar": "Gar", "Fix_mac": "Mac"}.get(species, ""), copy_id=(f"{'Gar' if species == 'Fix_gar' else 'Mac'}:{sid}" if cat else ""),
                         sequence=seq, orthogroup=og, membership_state=state if cat else "outgroup", excluded=False, copy_class="annotated protein-coding" if cat else "panel protein", groups={"hogX": hog}))
        if hits is not None:
            dom[sid] = hits
    # ---- OG1: lineage P and ancient paralogous lineage Q; architecture linker(60) + PFA(100) + linker(60)
    P = rnd(220); Q = mut(P, 0.30); Pc = mut(P, 0.03)                     # Pc = ancestor of the Gar / Mac clade
    hA = [(61, 160, "PFA")]
    g1 = mut(Pc, 0.04)
    add("G1", "Fix_gar", "OG1", g1, hits=hA, locus="LOC_A", rank=10, hog="H1"); add("G2", "Fix_gar", "OG1", mut(g1, 0.05), hits=hA, locus="LOC_A", rank=11, hog="H1")
    add("M1", "Fix_mac", "OG1", mut(Pc, 0.04), hits=hA, locus="LOC_B", rank=20, hog="H1")
    add("F1", "Fix_fus", "OG1", mut(Pc, 0.05)); add("A1", "Fix_apu", "OG1", mut(Pc, 0.05))
    od = mut(P, 0.12)
    for sid, sp, s in (("Da_P", "Dis_a", mut(mut(P, 0.10), 0.02)), ("Db_P", "Dis_b", None), ("Fc_P", "Far_c", mut(P, 0.12)), ("Od_P", "Out_d", od)):
        if sid == "Db_P":
            s = mut(seqs[-1]["sequence"], 0.03)
        add(sid, sp, "OG1", s)
    for i in range(4):                                                    # species-specific expansion in Out_d
        add(f"Od_E{i + 1}", "Out_d", "OG1", mut(seqs[-1]["sequence"] if i else mut(od, 0.25), 0.03))
    qa = mut(Q, 0.10)
    add("Da_Q", "Dis_a", "OG1", qa); add("Db_Q", "Dis_b", "OG1", mut(qa, 0.03)); add("Fc_Q", "Far_c", "OG1", mut(Q, 0.12)); add("Od_Q", "Out_d", "OG1", mut(Q, 0.12))
    # ---- OG2: members of lineage P that the orthogroup run separated
    add("g2x", "Fix_gar", "OG2", mut(Pc, 0.12), hits=hA, locus="LOC_A", rank=12, hog="H1"); add("m2x", "Fix_mac", "OG2", mut(Pc, 0.12), hits=hA, locus="LOC_B", rank=21, hog="H1")
    # ---- OG3: two unrelated architectures
    b = rnd(200); d = rnd(180)
    for sid, sp in (("G3b", "Fix_gar"), ("M3b", "Fix_mac"), ("F3b", "Fix_fus")):
        add(sid, sp, "OG3", mut(b, 0.05), hits=[(11, 80, "PFB"), (101, 190, "PFC")] if sp in ("Fix_gar", "Fix_mac") else None)
    for sid, sp in (("G3d", "Fix_gar"), ("M3d", "Fix_mac"), ("A3d", "Fix_apu")):
        add(sid, sp, "OG3", mut(d, 0.05), hits=[(21, 150, "PFD")] if sp in ("Fix_gar", "Fix_mac") else None)
    add("G3b2", "Fix_gar", "OG3", mut(b, 0.07), hits=[(11, 80, "PFB"), (101, 190, "PFC")]); add("G3d2", "Fix_gar", "OG3", mut(d, 0.07), hits=[(21, 150, "PFD")])
    # ---- OG4: related to OG1 at the domain level only
    x = rnd(240)
    for sid, sp in (("G4", "Fix_gar"), ("M4", "Fix_mac"), ("F4", "Fix_fus"), ("A4", "Fix_apu"), ("Fc4", "Far_c")):
        add(sid, sp, "OG4", mut(x, 0.06), hits=[(11, 110, "PFX"), (131, 230, "PFA")] if sp in ("Fix_gar", "Fix_mac") else None)
    # ---- OG5: long multi-domain proteins holding three PFA domains homologous to those of OG1
    z = rnd(150); domA = g1[60:160]
    long_ = z + rnd(40) + mut(domA, 0.15) + rnd(60) + mut(domA, 0.18) + rnd(60) + mut(domA, 0.20) + rnd(40)
    hL = [(11, 140, "PFZ"), (191, 290, "PFA"), (351, 450, "PFA"), (511, 610, "PFA")]
    add("G5", "Fix_gar", "OG5", mut(long_, 0.02), hits=hL, locus="LOC_C", rank=40); add("M5", "Fix_mac", "OG5", mut(long_, 0.03), hits=hL, locus="LOC_D", rank=41)
    # ---- candidates outside every orthogroup
    add("gMiss", "Fix_gar", "", mut(g1, 0.08), state="candidate", hits=hA, locus="LOC_A", rank=13, hog="H1")
    add("gFrag", "Fix_gar", "", mut(g1, 0.05)[:90], state="candidate", locus="LOC_A", rank=14)
    add("gRand", "Fix_gar", "", rnd(210), state="candidate", locus="LOC_Z", rank=99)
    seqs.append(dict(seq_id="gWin", species="Fix_gar", catalogue=True, hap="Gar", copy_id="Gar:window:1", sequence="", orthogroup="", membership_state="candidate", excluded=False,
                     copy_class="unannotated candidate", groups={}))
    neg = {f"NEG{i:02d}": rnd(rng.randint(150, 320)) for i in range(40)}
    return dict(seqs=seqs, domains=dom, neg=neg, old_trees={"T_old": (OLD_TREE, lambda lab: lab)}, tier=lambda r: TIER.get(r["species"], "C"),
                synteny=[("G1", "M1", "pangene", "pg1"), ("gMiss", "M1", "pangene", "pg1b")], group_schemes=("hogX",), lineage_Q=["Da_Q", "Db_Q", "Fc_Q", "Od_Q"])


def positions(fx):
    """locus and rank per sequence (planted with the sequences)"""
    P = {"G1": ("LOC_A", 10), "G2": ("LOC_A", 11), "g2x": ("LOC_A", 12), "gMiss": ("LOC_A", 13), "gFrag": ("LOC_A", 14), "gWin": ("LOC_A", 15), "M1": ("LOC_B", 20), "m2x": ("LOC_B", 21),
         "G5": ("LOC_C", 40), "M5": ("LOC_D", 41), "gRand": ("LOC_Z", 99)}
    return {s: dict(locus=l, rank=r) for s, (l, r) in P.items()}
