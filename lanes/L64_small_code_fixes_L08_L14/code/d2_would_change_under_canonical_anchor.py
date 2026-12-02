"""L64: every catalogue row of ONE family that WOULD change under copies.py rule g (settings['canonical_model_anchor'] ON), without
touching the record. The b2 step (B2.run_family, catalogue haplotypes only: outgroups=False, multik=False, as b4 calls it) is run
twice from the frozen cut of the family, switch OFF (= the record) and ON, into scratch folders on D:. Nothing is written into a
record folder or a frozen cut.

    python -B d2_would_change_under_canonical_anchor.py TRIM <out.tsv>

Rows of the table: copy rows that exist under one setting only, or whose coordinates, sources, linked sources, flags, class,
membership state, eligibility or eligibility reasons differ. Exclusion wording: both runs are made with the wording of the record
(the exclusion-name key is removed from the ON rows before the eligibility step is compared) so that only rule g is measured.
"""
import json, os, sys, time
sys.dont_write_bytecode = True
CODE = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code"
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, "validation"))
import b2_family_repertoire as B2
import gfcgraph as G
from gfcgraph import eligibility as E

SCR = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L64_would_change"
fam, out = sys.argv[1], sys.argv[2]; fix = os.path.join(CODE, "fixtures", B2.FAMILIES[fam]["fix"]); t0 = time.time()
# rule g is measured alone: the wording of an exclusion reason must be the same in both runs
_orig = E.exclusion_reasons
E.exclusion_reasons = lambda row: [E.EXCLUDED_INTERVAL]


def state(switch):
    g, el, man = B2.run_family(fam, fix, os.path.join(SCR, f"{fam}_{switch}"), outgroups=False, multik=False, canonical_anchor=switch); N = g.nodes; rows = {}
    elig = {r["copy_id"]: r for r in el if r.get("catalogue") and r.get("copy_id") and not r["seq_id"].startswith(("L13|", "H1|", "ADD|"))}
    for c in g.nodes_of("copy"):
        a = N[c]; e = elig.get(c)
        rows[c] = dict(hap=a["hap"], chrom=a["chrom"], start=a["start"], end=a["end"], strand=a["strand"], copy_class=a["copy_class"], gene_ids=";".join(a["gene_ids"]), sources=";".join(a["sources"]),
                       linked_sources=";".join(a["linked_sources"]), flags=";".join(a["flags"]), merge_alt_ids=";".join(a["merge_alt_ids"]), excluded=a["excluded"], anchor_source=a["anchor_source"],
                       b2_candidate_row="yes" if e else "no", membership_state=e["membership_state"] if e else "", eligible=str(e["eligible"]) if e else "", reasons="; ".join(e["reasons"]) if e else "",
                       evidence=sorted(g.sources(c, "evidence_of")))
    where = {}                                    # evidence record -> where it is under this setting
    for c in g.nodes_of("copy"):
        for ev in g.sources(c, "evidence_of"):
            where.setdefault(ev, []).append(("core", c))
    for e in g.edges_of("alt_model_of"):
        where.setdefault(e["src"], []).append((e["role"], e["dst"]))
    info = dict(copies=len(rows), digest=g.digest(), catalogue_digest=G.catalogue_digest(g), settings_key="canonical_model_anchor" in g.settings, meta=g.meta.get("canonical_model_anchor", {}),
                eligible={h: sum(1 for r in rows.values() if r["hap"] == h and r["eligible"] == "True") for h in ("Gar", "Mac")}, median=man.get("median_length_of_supported_models"),
                scopes={k: (v["sequences"], v["md5"]) for k, v in man["scopes"].items()})
    return rows, where, info


off, w_off, i_off = state("off"); on, w_on, i_on = state("on")
keys = ("start", "end", "strand", "copy_class", "sources", "linked_sources", "flags", "merge_alt_ids", "excluded", "membership_state", "eligible", "reasons")
res = []
for c in sorted(set(off) | set(on), key=lambda c: ((off.get(c) or on[c])["hap"], (off.get(c) or on[c])["chrom"], (off.get(c) or on[c])["start"], c)):
    x, y = off.get(c), on.get(c); z = y or x
    if x and y and all(x[k] == y[k] for k in keys):
        continue
    if not x:
        kind = "row gained: " + ("canonical gene model kept as a copy row (no row of its own with the rule off)" if "canonical_model_kept" in y["flags"] else "released from a dissolved component")
        note = "records with the rule off: " + "; ".join(sorted({f"{role} of {dst}" for ev in y["evidence"] for role, dst in w_off.get(ev, [])}))[:600]
    elif not y:
        dst = sorted({f"{role} of {d}" for ev in x["evidence"] for role, d in w_on.get(ev, [])})
        kind = "row lost: " + ("de novo model, now alternative model of the kept gene model" if any(t.startswith("alternative_model") for t in dst) else "alignment / candidate window, now contained fragment of a copy" if any(t.startswith("contained_fragment") for t in dst)
                               else "now spanning alignment linked to the copies under it" if any(t.startswith("spanning_alignment") for t in dst) else "its records are core evidence of another row" if any(t.startswith("core") for t in dst) else "other")
        note = "records with the rule on: " + "; ".join(dst)[:600]
    else:
        d = [k for k in keys if x[k] != y[k]]
        kind = "row changed: " + ("eligibility" if "eligible" in d else "coordinates or sources" if set(d) & {"start", "end", "sources", "strand", "copy_class"} else "flags or linked evidence only" if set(d) <= {"flags", "linked_sources", "merge_alt_ids"} else "reasons / state text only")
        note = "differs in: " + ", ".join(d)
    res.append(dict(family=fam, hap=z["hap"], copy_id=c, chrom=z["chrom"], start=z["start"], end=z["end"], span_bp=z["end"] - z["start"] + 1, copy_class=z["copy_class"], gene_ids=z["gene_ids"], change=kind,
                    row_rule_off="copy row" if x else "no copy row", row_rule_on="copy row" if y else "no copy row", b2_candidate_row_off=x["b2_candidate_row"] if x else "", b2_candidate_row_on=y["b2_candidate_row"] if y else "",
                    membership_state_off=x["membership_state"] if x else "", membership_state_on=y["membership_state"] if y else "", tree_eligible_off=x["eligible"] if x else "", tree_eligible_on=y["eligible"] if y else "",
                    sources_off=x["sources"] if x else "", sources_on=y["sources"] if y else "", linked_sources_off=x["linked_sources"] if x else "", linked_sources_on=y["linked_sources"] if y else "",
                    flags_off=x["flags"] if x else "", flags_on=y["flags"] if y else "", merge_alt_ids_on=y["merge_alt_ids"] if y else "", reasons_off=x["reasons"] if x else "", reasons_on=y["reasons"] if y else "", note=note))
cols = list(res[0]) if res else ["family"]
with open(out, "w", encoding="utf-8", newline="\n") as f:
    f.write(f"# L64 2026-12-01. {fam}: catalogue copy rows (b2 graph of the frozen cut) that WOULD change with settings['canonical_model_anchor'] ON (copies.py rule g, gfcgraph {G.__version__}). PROVISIONAL; the record was NOT changed: "
            f"both builds were written to {SCR}. rule off = the record (catalogue digest {i_off['catalogue_digest']}); rule on: catalogue digest {i_on['catalogue_digest']}. Copy rows off / on: {i_off['copies']} / {i_on['copies']}; "
            f"tree-eligible catalogue copies Gar / Mac off: {i_off['eligible']['Gar']} / {i_off['eligible']['Mac']}, on: {i_on['eligible']['Gar']} / {i_on['eligible']['Mac']}.\n")
    f.write("\t".join(cols) + "\n")
    for r in res:
        f.write("\t".join(str(r[c]) for c in cols) + "\n")
summ = dict(family=fam, seconds=round(time.time() - t0, 1), off=i_off, on=i_on, rows_that_change=len(res), by_hap_and_change={})
for r in res:
    k = f"{r['hap']} | {r['change']}"; summ["by_hap_and_change"][k] = summ["by_hap_and_change"].get(k, 0) + 1
summ["by_hap_and_change"] = dict(sorted(summ["by_hap_and_change"].items()))
summ["gained_gene_rows"] = [dict(copy_id=r["copy_id"], span_bp=r["span_bp"], flags_on=r["flags_on"], membership_state_on=r["membership_state_on"], tree_eligible_on=r["tree_eligible_on"], b2_candidate_row_on=r["b2_candidate_row_on"]) for r in res if r["change"].startswith("row gained")]
with open(out[:-4] + ".summary.json", "w", encoding="utf-8") as f:
    json.dump(summ, f, indent=1, default=str)
print(json.dumps({k: summ[k] for k in ("family", "seconds", "rows_that_change", "by_hap_and_change")}, indent=1))
print("off:", json.dumps(i_off, default=str)); print("on:", json.dumps(i_on, default=str))
