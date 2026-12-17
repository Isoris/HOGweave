"""tiptracks: a clade of a stored gene tree with observed tracks at its tips (lane WL135, 17 Dec 2026; contract CONTRACTS_r01 section e).

Input: the stored figure tables of the B4 step (leaves and nodes of every tree) and the ArchWeave domain atlas (domain_instance.tsv,
architecture.tsv; read as tables, no import). Output: the observed leaf states as a table and one figure: tree, tree-group strip,
mark of the declared set of copies, domain architecture along the protein.

What is observed and what is not:
  * a leaf state has kind `observed`; nothing is reconstructed at inner nodes here;
  * a species without a domain run is `not assessed`, never `no domain`; a searched protein without a domain is `run_no_hit`;
  * a leaf gets a copy's state only through the full copy id (<Hap>:<gene copy>) that the leaf table states. A Gar and a Mac leaf
    with one gene id are two leaves; a leaf without a copy id is `not assessed`, nothing is matched by name;
  * the tree is rooted for DISPLAY only (the root of the file, or the stated edge). No root is chosen and no age is given;
  * a copy can have one protein in the tree and another one in the domain search. Where the sequences of both are given they are compared;
    a leaf with two different proteins says so on the page, a leaf without the comparison is `not checked`;
  * the label of a copy is the one that the identity guard gives (weaveguard.py); without it the record key with a sign, and the page
    carries the mark RAW / UNBOUND. No source name is printed;
  * a comment line of an input with the word PROVISIONAL is carried to every table and printed on the figure.

The displayed clade is the smallest clade of the displayed tree that holds at least `share` of the declared copies with a leaf.
Copies of the declared set outside it are listed below the tree with their reason; none is left out silently.

The Tree class follows lanes/L88_family_trees_for_SI/code/l88_family_trees.py (class Tree, annotate, collapsed clades, support
marks), reduced to what is needed here."""
import collections
import hashlib
import os

from . import figstyle as S, locusmap as LM, weaveguard as WG

NAME = "tiptracks"
VERSION = "0.2.0.dev0"
LEAF_STATE_COLS = ["tree_id", "leaf_id", "character", "seq_id", "state", "source_id", "kind", "copy_id", "haplotype_or_species", "state_seq_id", "protein_check", "reason"]
SHOWN_COLS = ["row", "row_kind", "label", "object_key"] + WG.IDENTITY_COLS + ["haplotype", "copy_id", "leaf_ids", "n_leaves", "in_declared_set", "group", "group_kind", "call_state", "architecture", "n_instances", "protein_len", "protein_check", "reason"]
AUDIT_COLS = ["item", "value", "detail"]
HAPS = {"Clarias_gariepinus": "Gar", "Clarias_macrocephalus": "Mac"}
MAX_H = 247.0                                                # mm, page limit of the manuscript figures
SUPPORT = (80.0, 95.0)                                       # SH-aLRT, UFBoot of the stored high-confidence rule
# no species colour (blue, red) and no tree-group colour (teal, orange) is used for a domain
DOMAIN_COLOURS = {"RING": "#4d4d4d", "B-box": "#66a61e", "coiled_coil": "#b4bcc4", "B30.2_profile": "#efe3cf", "PRY": "#e6ab02", "SPRY": "#a6761d"}
BACKGROUND_DOMAINS = ("B30.2_profile",)                      # a wide profile that covers other domains: drawn behind them
OTHER_DOMAIN = "#d9c9e8"


class TipTrackError(ValueError):
    pass


def comments(path):
    """comment lines of a stored table without the leading '#'"""
    out = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            out.append(line[1:].strip())
    return out


def provisional(paths):
    """the first sentence of every input comment that says PROVISIONAL"""
    out = []
    for p in paths:
        for c in comments(p):
            if "PROVISIONAL" in c:
                t = "%s: %s" % (os.path.basename(p), c.split(". ")[0])
                if t not in out:
                    out.append(t)
    return out


# --------------------------------------------------------------------------------------------------------------- tree
class Tree:
    """unrooted tree from the stored node table, rooted for display; see the module text for its origin"""

    def __init__(self, nodes):
        self.adj, self.edge, self.leaf, self.parent, self.root = collections.defaultdict(dict), {}, {}, {}, None
        for r in nodes:
            i = int(r["node_index"])
            if r["is_leaf"] == "True":
                self.leaf[i] = r["label_as_given"]
            if r["parent_index"] == "":
                if self.root is not None:
                    raise TipTrackError("two roots in one tree: nodes %d and %d" % (self.root, i))
                self.root = i
                continue
            p = int(r["parent_index"])
            if i in self.edge:
                raise TipTrackError("node %d is listed twice" % i)
            num = [float(r[k]) if r[k] not in ("", None) else None for k in ("branch_length", "support_1", "support_2")]
            self.edge[i], self.parent[i] = (num[0] or 0.0, num[1], num[2]), p
            self.adj[p][i] = self.adj[i][p] = i
        if self.root is None:
            raise TipTrackError("the tree has no root node as stored")

    def rooted(self, edge=None):
        """nested dicts; edge = None keeps the root of the file, (parent, child) puts the display root in the middle of that edge"""
        if edge is None:
            root = dict(id=self.root, len=0.0, sh=None, uf=None, ch=[])
            stack = [(root, v, self.root, 1.0) for v in self.adj[self.root]]
        else:
            p, c = edge
            if self.parent.get(c) != p:
                raise TipTrackError("%s-%s is not a branch of the stored tree" % (p, c))
            root = dict(id="display root", len=0.0, sh=None, uf=None, ch=[])
            stack = [(root, p, c, 0.5), (root, c, p, 0.5)]
        seen = 1
        while stack:
            par, u, came, part = stack.pop()
            ln, sh, uf = self.edge[self.adj[u][came]]
            n = dict(id=u, len=ln * part, sh=sh, uf=uf, ch=[])
            par["ch"].append(n)
            seen += 1
            if u in self.leaf:
                n["leaf"] = u
            else:
                stack += [(n, v, u, 1.0) for v in self.adj[u] if v != came]
        if seen != len(self.adj) + (edge is not None):
            raise TipTrackError("the stored nodes do not form one connected tree")
        return root


def annotate(root):
    """depth and leaves of every node; returns the nodes, parents first"""
    order, stack = [], [(root, 0.0)]
    while stack:
        x, d = stack.pop()
        x["depth"] = d + x["len"]
        order.append(x)
        stack += [(c, x["depth"]) for c in x["ch"]]
    for x in reversed(order):
        x["leaves"] = [x["leaf"]] if "leaf" in x else [i for c in x["ch"] for i in c["leaves"]]
    return order


def displayed_clade(order, marked, share):
    """smallest clade with at least `share` of the marked leaves"""
    if not marked:
        raise TipTrackError("no leaf of this tree belongs to the declared set of copies")
    if not 0 < share <= 1:
        raise TipTrackError("share is a part of the marked leaves, above 0 and at most 1")
    ok = [x for x in order if sum(i in marked for i in x["leaves"]) >= share * len(marked) - 1e-9]
    return min(ok, key=lambda x: len(x["leaves"]))


def check_leaves(tree, leaves):
    """leaf table and node table name the same leaves; returns {node index: leaf row}"""
    out, ids = {}, set()
    for r in leaves:
        i = int(r["node_index"])
        if i in out or r["leaf_id"] in ids:
            raise TipTrackError("leaf listed twice: %s" % r["leaf_id"])
        if tree.leaf.get(i) != r["leaf_label"]:
            raise TipTrackError("leaf %s is not node %d of the node table" % (r["leaf_label"], i))
        want = HAPS.get(r["species"], "")
        if r["hap"] != want or (r["copy_id"] and not r["copy_id"].startswith(want + ":")):
            raise TipTrackError("%s: species %s, haplotype %r and copy id %r do not agree" % (r["leaf_id"], r["species"], r["hap"], r["copy_id"]))
        out[i] = r
        ids.add(r["leaf_id"])
    if len(out) != len(tree.leaf):
        raise TipTrackError("%d leaves in the node table, %d in the leaf table" % (len(tree.leaf), len(out)))
    return out


# ------------------------------------------------------------------------------------------------------- observed states
def architecture_index(rows, call_basis):
    out = {}
    for r in rows:
        if r["call_basis"] != call_basis:
            continue
        if r["copy_id"] in out:
            raise TipTrackError("two architecture rows of %s under %s" % (r["copy_id"], call_basis))
        out[r["copy_id"]] = r
    if not out:
        raise TipTrackError("the architecture table has no row of the call basis %r" % call_basis)
    return out


def domain_state(copy_id, species, arch):
    """(state, architecture row or None, reason). The word `no domain` is never given without a search"""
    if species not in HAPS:
        return "not assessed", None, "no domain run for this species"
    if not copy_id:
        return "not assessed", None, "the leaf has no copy id in the leaf table"
    a = arch.get(copy_id)
    if a is None:
        return "not assessed", None, "copy not in the domain atlas"
    return a["call_state"], a, a.get("reason", "")


def fasta_md5(path, ids):
    """{id: (md5 of the residues, number of residues)} of the wanted records; a stop sign at the end is not a residue"""
    out, name, seq = {}, None, []

    def close():
        if name in ids:
            s = "".join(seq).rstrip("*.").upper()
            if out.setdefault(name, (hashlib.md5(s.encode()).hexdigest(), len(s)))[0] != hashlib.md5(s.encode()).hexdigest():
                raise TipTrackError("%s: two sequences under the id %s" % (path, name))
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                close()
                name, seq = line[1:].split()[0], []
            elif name in ids:
                seq.append(line.strip())
    close()
    return out


def protein_check(leaf_rows, arch, tree_proteins=None, searched_proteins=None):
    """{leaf id: (word, text)}: is the protein of the leaf the one that the domain search read? word: same, different, not checked.
    The two records are those that the tables name; their sequences are compared, never the ids. tree_proteins / searched_proteins:
    {haplotype: FASTA}"""
    if bool(tree_proteins) != bool(searched_proteins):
        raise TipTrackError("the proteins of the tree and of the domain search are given together")
    pair = {}
    for r in leaf_rows:
        a = arch.get(r["copy_id"]) if r["copy_id"] else None
        if a is not None and a["call_state"] != "not assessed":
            pair[r["leaf_id"]] = (r["hap"], r["seq_id"], a["seq_id"].split(":", 2)[2] if a["seq_id"].count(":") >= 2 else "")
    T = {h: fasta_md5(p, {t for k, t, _s in pair.values() if k == h}) for h, p in (tree_proteins or {}).items()}
    Q = {h: fasta_md5(p, {s for k, _t, s in pair.values() if k == h and s}) for h, p in (searched_proteins or {}).items()}
    out = {}
    for r in leaf_rows:
        k = r["leaf_id"]
        if k not in pair:
            out[k] = ("not checked", "not checked {no protein was searched}")
            continue
        h, t, s = pair[k]
        a, b = T.get(h, {}).get(t), Q.get(h, {}).get(s)
        out[k] = ("not checked", "not checked {no sequences given}") if not tree_proteins else ("not checked", "not checked {the domain table names no protein record}") if not s else \
            ("not checked", "not checked {sequence of %s not found}" % (t if not a else s)) if not a or not b else ("same", "same protein sequence") if a[0] == b[0] else \
            ("different", "different protein: tree %s, %d residues; domain search %s, %d residues {definition}" % (t, a[1], s, b[1]))
    return out


def leaf_states(tree_id, leaf_rows, arch, call_basis, sources, checks=None):
    """contract e leaf_state rows (kind observed): tree group and domain architecture of every leaf of the tree"""
    checks = checks or {}
    out = []
    for r in leaf_rows:
        sp = r["species"]
        who = r["hap"] or sp
        base = dict(tree_id=tree_id, leaf_id=r["leaf_id"], seq_id="protein:%s:%s" % (who, r["seq_id"]), kind="observed", copy_id=r["copy_id"], haplotype_or_species=who)
        g = bool(r["copy_id"]) and bool(r["state_with_kind"])
        out.append(dict(base, character="tree_group", state=(r["group"] + " | " if r["group"] else "") + r["state_with_kind"] if g else "not assessed", source_id=sources["leaves"], state_seq_id="",
                        reason="" if g else "not a copy of the catalogue"))
        st, a, why = domain_state(r["copy_id"], sp, arch)
        out.append(dict(base, character="architecture:" + call_basis, state=a["arch_types"] if st == "called" else st, source_id=sources["architecture"], state_seq_id=a["seq_id"] if a else "", reason=why,
                        protein_check=checks.get(r["leaf_id"], ("", "not checked {no sequences given}"))[1]))
    return out


# ------------------------------------------------------------------------------------------------------------- rows drawn
def layout(top, order, info):
    """rows of the tree part: every Gar and Mac leaf alone, clades without one collapsed. Sets y (row number) in the nodes"""
    inside = []
    stack = [top]
    while stack:
        x = stack.pop()
        inside.append(x)
        x["ch"].sort(key=lambda c: (len(c["leaves"]), min(info[i]["leaf_id"] for i in c["leaves"])))
        stack += x["ch"]
    rows, stack = [], [top]
    while stack:
        x = stack.pop()
        if "leaf" in x and info[x["leaf"]]["hap"]:
            x["y"] = len(rows)
            rows.append(dict(kind="leaf", node=x))
        elif not any(info[i]["hap"] for i in x["leaves"]):
            x["y"], x["collapsed"] = len(rows), True
            rows.append(dict(kind="collapsed clade" if len(x["leaves"]) > 1 else "leaf of another species", node=x))
        else:
            stack += reversed(x["ch"])
    for x in reversed(inside):
        if "y" not in x and x["ch"] and all("y" in c for c in x["ch"]):
            x["y"] = (x["ch"][0]["y"] + x["ch"][-1]["y"]) / 2
    return rows


def build(leaves, nodes, tree_id, arch_rows, instances, call_basis, declared, share=0.85, root_edge=None, checks=None):
    """everything the figure shows, without drawing"""
    mine = [r for r in leaves if r["tree_id"] == tree_id]
    tree = Tree([r for r in nodes if r["tree_id"] == tree_id])
    info = check_leaves(tree, mine)
    arch = architecture_index(arch_rows, call_basis)
    if len(set(declared)) != len(declared):
        raise TipTrackError("a copy is listed twice in the declared set")
    lost = [c for c in declared if c not in arch]
    if lost:
        raise TipTrackError("%d declared copies have no row in the domain atlas, e.g. %s" % (len(lost), lost[0]))
    dom = collections.defaultdict(list)
    for r in instances:
        if r["call_basis"] == call_basis and r["call_state"] == "called":
            dom[r["copy_id"]].append((r["acc"], int(r["start0"]), int(r["end0"])))
    D = set(declared)
    marked = {i for i, r in info.items() if r["copy_id"] in D}
    order = annotate(tree.rooted(root_edge))
    top = displayed_clade(order, marked, share)
    rows = layout(top, order, info)
    shown = []

    checks = checks or {}

    def entry(kind, label, hap, copy_id, ids, r, species):
        k = copy_id or ("protein:%s:%s" % (hap, r["seq_id"]) if hap else "")
        st, a, why = domain_state(copy_id, species, arch)
        if a is not None and a["n_instances"] not in ("", None) and int(a["n_instances"]) != len(dom.get(copy_id, [])):
            raise TipTrackError("%s: %s instances in the architecture table, %d in the instance table" % (copy_id, a["n_instances"], len(dom.get(copy_id, []))))
        c = checks.get(ids[0], ("not checked", "not checked {no sequences given}")) if hap and ids else ("", "")
        return dict(row=len(shown) + 1, row_kind=kind, label=WG.raw_label(k) if k else label, object_key=k, protein_word=c[0], protein_check=c[1], haplotype=hap, copy_id=copy_id, leaf_ids=";".join(ids), n_leaves=len(ids), in_declared_set="yes" if copy_id in D else "no",
                    group=r.get("group", ""), group_kind=r.get("group_kind", ""), call_state=st, architecture=a["arch_types"] if a else "", n_instances=a["n_instances"] if a else "",
                    protein_len=a.get("protein_len", "") if a else "", reason=why, domains=dom.get(copy_id, []) if st == "called" else [])
    for w in rows:
        x = w["node"]
        rs = [info[i] for i in x["leaves"]]
        if w["kind"] == "leaf":
            r = rs[0]
            shown.append(entry("leaf", "", r["hap"], r["copy_id"], [r["leaf_id"]], r, r["species"]))
        else:
            sp = sorted(collections.Counter(r["species"] for r in rs).items(), key=lambda t: (-t[1], t[0]))
            shown.append(entry(w["kind"], "; ".join("%s %d" % t for t in sp), "", "", [r["leaf_id"] for r in rs], {}, sp[0][0]))
    n_tree = len(shown)
    tip = {r["copy_id"]: r for r in leaves if r["copy_id"]}
    here = {info[i]["copy_id"] for i in top["leaves"]}
    for c in sorted(D - here, key=lambda c: (c not in tip, c)):
        r = tip.get(c, {})
        why = "no leaf in any stored tree" if not r else "leaf elsewhere in this tree" if r["tree_id"] == tree_id else "leaf in tree %s" % r["tree_id"]
        e = entry("declared copy outside the clade", "", c.split(":")[0], c, [r["leaf_id"]] if r else [], r, {v: k for k, v in HAPS.items()}[c.split(":")[0]])
        e["place"] = why
        shown.append(e)
    tops = [info[i] for i in top["leaves"]]
    n = dict(leaves_shown=len(tops), leaves_tree=len(info), gar=sum(r["hap"] == "Gar" for r in tops), mac=sum(r["hap"] == "Mac" for r in tops), other=sum(not r["hap"] for r in tops),
             declared=len(D), declared_in_tree=len(marked), declared_in_clade=sum(r["copy_id"] in D for r in tops), rows_tree=n_tree, rows_outside=len(shown) - n_tree)
    n["kinds"] = dict(collections.Counter(r["group_kind"] for r in tops if r["copy_id"] and r["group_kind"]))
    got = {e["copy_id"] for e in shown if e["in_declared_set"] == "yes"}
    if got != D or sum(e["n_leaves"] for e in shown[:n_tree]) != len(tops):
        raise TipTrackError("a declared copy or a leaf of the clade is not on the page")
    return dict(tree_id=tree_id, top=top, shown=shown, n=n, info=info, arch=arch, leaves=mine, support=(top["sh"], top["uf"]), share=share, root_edge=root_edge, call_basis=call_basis)


# ------------------------------------------------------------------------------------------------------------------ figure
def _species(label):
    """`Channallabes_apus 12; Clarias_fuscus 1` -> italic names with counts. Only the genus of the two haplotype species is shortened:
    `C. apus` would be read as a Clarias"""
    out = []
    for part in label.split("; "):
        sp, k = part.rsplit(" ", 1)
        g, _, e = sp.partition("_")
        out.append(r"$\mathit{%s\ %s}$ %s" % ("C." if g == "Clarias" else g, e.replace("_", r"\,"), k))
    return ", ".join(out)


def check_page(fig):
    """every text inside the page, no two texts on each other; refuses the figure otherwise. A text is measured at the resolution of
    the screen and at 600 dpi: hinted bold text is about 2 % wider in the file than on the screen"""
    from matplotlib.backends.backend_agg import RendererAgg
    from matplotlib.transforms import Bbox
    fine, f = RendererAgg(16, 16, 600), fig.dpi / 600.0
    fig.canvas.draw()
    ren, box = fig.canvas.get_renderer(), []
    for t in [t for a in fig.axes for t in a.texts] + list(fig.texts):
        if t.get_text().strip():
            a, b = t.get_window_extent(ren), t.get_window_extent(fine, dpi=600)
            box.append((t.get_text(), Bbox.from_extents(min(a.x0, b.x0 * f), min(a.y0, b.y0 * f), max(a.x1, b.x1 * f), max(a.y1, b.y1 * f))))
    W, H = fig.bbox.width, fig.bbox.height
    bad = ["outside the page: " + t for t, b in box if b.x0 < 0 or b.y0 < 0 or b.x1 > W or b.y1 > H]
    tol = fig.dpi / 72.0 * 0.6
    for i, (t, b) in enumerate(box):
        bad += ["on each other: %s / %s" % (t, u) for u, c in box[i + 1:] if min(b.x1, c.x1) - max(b.x0, c.x0) > tol and min(b.y1, c.y1) - max(b.y0, c.y0) > 2 * tol]
    if bad:
        raise TipTrackError("%d text defects, e.g. %s" % (len(bad), "; ".join(bad[:3])))
    return len(box)


def _note(e):
    return "; ".join(["searched, no domain found"] * (e["call_state"] == "run_no_hit") + ["different protein in the tree"] * (e["protein_word"] == "different"))


def resolve_labels(res, page):
    """the labels and identity states of the guard, written into the rows of the page"""
    rows = [e for e in res["shown"] if e["object_key"]]
    for e, a in zip(rows, page.ask([dict(object_key=e["object_key"]) for e in rows])):
        e["label"] = a["figure_label"]
        e.update({c: a[c] for c in WG.IDENTITY_COLS})


def draw(res, set_label, banner_lines=(), row_mm=2.45, width=183.0, key_lines=()):
    """tree | leaf label | tree group | declared set | domains along the protein"""
    from matplotlib.patches import Polygon, Rectangle
    S.setup()
    sh, n, nt = res["shown"], res["n"], res["n"]["rows_tree"]
    HEAD, GAP, FOOT = 23.5 + 2.6 * max(0, len(banner_lines) - 1), 7.5 if n["rows_outside"] else 0.0, 15.5 + 2.6 * len(key_lines)
    H = HEAD + row_mm * len(sh) + GAP + FOOT
    if H > MAX_H:
        raise TipTrackError("the page needs %.0f mm, the limit is %.0f mm: lower row_mm (text stays at %.1f pt) or the share" % (H, MAX_H, S.FS_MIN))
    if row_mm < 2.2:
        raise TipTrackError("rows below 2.2 mm do not hold text of %.1f pt" % S.FS_MIN)
    fig = S.new_figure(width, H)
    ax = S.canvas_mm(fig, 0, 0, width, H)
    X0, X1, XL, XG, XU, XD, XE = 4.0, 55.0, 57.5, 86.0, 90.0, 94.5, 147.0
    from matplotlib.backends.backend_agg import RendererAgg
    fine = RendererAgg(16, 16, 600)

    def widest(texts):
        out = 0.0
        for s in {s for s in texts if s}:
            t = ax.text(0, 0, s, fontsize=S.FS_MIN)
            out = max(out, t.get_window_extent(fine, dpi=600).width / 600 * 25.4)
            t.remove()
        return out
    XE = min(XE, width - 2.5 - widest(_note(e) for e in sh))   # a longer note shortens the protein track
    XR, need = XE + 1.5, widest(e["label"] for e in sh if e["haplotype"])
    step_right = max(0.0, XL + need + 1.2 - XG)               # a longer resolved label moves the columns, it is not cut
    XG, XU, XD = XG + step_right, XU + step_right, XD + step_right
    if XE - XD < 25:
        raise TipTrackError("a label of %.0f mm leaves no room for the protein" % need)
    y = lambda i: HEAD + (i + 0.5) * row_mm + (GAP if i >= nt else 0.0)  # noqa: E731
    say = lambda px, py, s, **k: ax.text(px, py, s, **dict(dict(fontsize=S.FS_MIN, va="center", ha="left", color=S.NAVY), **k))  # noqa: E731
    top = res["top"]
    base = top["depth"]
    nodes, stack = [], [top]
    while stack:
        x = stack.pop()
        nodes.append(x)
        if not x.get("collapsed"):
            stack += x["ch"]
    below = {}

    def far(x):
        st, d = [x], x["depth"]
        while st:
            z = st.pop()
            d = max(d, z["depth"])
            st += z["ch"]
        return d
    for x in nodes:
        if x.get("collapsed"):
            below[id(x)] = far(x)
    depth = max([x["depth"] for x in nodes] + list(below.values())) - base or 1.0
    px = lambda d: X0 + (d - base) / depth * (X1 - X0)  # noqa: E731
    kw = dict(color=S.NAVY, lw=0.45, solid_capstyle="butt", zorder=2)
    marks = collections.Counter()
    for x in nodes:
        yv = y(x["y"])
        if x is not top:
            ax.plot([px(x["depth"] - x["len"]), px(x["depth"])], [yv, yv], **kw)
        x["xtip"] = px(x["depth"])
        if x.get("collapsed"):
            if len(x["leaves"]) > 1:
                x["xtip"] = max(px(below[id(x)]), px(x["depth"]) + 1.6)
                ax.add_patch(Polygon([[px(x["depth"]), yv], [x["xtip"], yv - row_mm * 0.36], [x["xtip"], yv + row_mm * 0.36]], closed=True, fc=S.GREY_OUT, ec=S.MUTED, lw=0.3, zorder=2))
        elif x["ch"]:
            ax.plot([px(x["depth"])] * 2, [y(min(c["y"] for c in x["ch"])), y(max(c["y"] for c in x["ch"]))], **kw)
            if x["sh"] is not None and x["uf"] is not None and x is not top:
                if x["sh"] >= SUPPORT[0] and x["uf"] >= SUPPORT[1]:
                    ax.plot([px(x["depth"])], [yv], "o", ms=2.0, mfc=S.NAVY, mec=S.NAVY, mew=0.3, zorder=4)
                    marks["filled"] += 1
                elif x["uf"] >= 70:
                    ax.plot([px(x["depth"])], [yv], "o", ms=2.0, mfc="white", mec=S.NAVY, mew=0.35, zorder=4)
                    marks["open"] += 1
    longest = max([int(e["protein_len"]) for e in sh if e["protein_len"]] + [b for e in sh for _a, _s, b in e["domains"]] + [1])
    aa = lambda v: XD + v / longest * (XE - XD)  # noqa: E731
    by_row = {x["y"]: x for x in nodes if "leaf" in x or x.get("collapsed")}
    used, h = collections.OrderedDict(), row_mm * 0.72
    for i, e in enumerate(sh):
        yv, hap = y(i), e["haplotype"]
        x = by_row.get(i) if i < nt else None
        if x is not None:
            ax.plot([x["xtip"] + 0.5, XL - 0.6], [yv, yv], color=S.GREY_LINK, lw=0.3, ls=(0, (1, 2)), zorder=1)
        say(XL, yv, e["label"] if hap else _species(e["label"]), color=S.SPECIES_COLOUR.get(hap, S.MUTED) if hap else "#5b6770")
        if e["group"]:
            k = e["group_kind"]
            ax.add_patch(Rectangle((XG, yv - h / 2), 2.0, h, fc=S.TEAL if k == "hog" else S.ORANGE if k == "residual" else "white", ec="white" if k == "residual" else S.TEAL,
                                   hatch="//////" if k == "residual" else None, lw=0.0 if k == "residual" else 0.4, zorder=2))
        if e["in_declared_set"] == "yes":
            ax.plot([XU + 0.9], [yv], "s", ms=2.6, mfc=S.NAVY, mec=S.NAVY, mew=0, zorder=3)
        if e["call_state"] == "not assessed":
            ax.add_patch(Rectangle((XD, yv - h / 2), XE - XD, h, fc="white", ec=S.GREY_OUT, hatch="/////", lw=0.3, zorder=1))
        else:
            end = int(e["protein_len"]) if e["protein_len"] else longest
            ax.plot([aa(0), aa(end)], [yv, yv], color=S.MUTED, lw=0.5, zorder=1)
            for acc, a, b in sorted(e["domains"], key=lambda t: t[0] not in BACKGROUND_DOMAINS):
                wide = acc in BACKGROUND_DOMAINS
                ax.add_patch(Rectangle((aa(a), yv - h * (0.5 if wide else 0.36)), aa(b) - aa(a), h * (1.0 if wide else 0.72), fc=DOMAIN_COLOURS.get(acc, OTHER_DOMAIN),
                                       ec="#b9a27e" if wide else "none", lw=0.25 if wide else 0, zorder=2 if wide else 3))
                used[acc] = used.get(acc, 0) + 1
        note = _note(e)
        if "place" in e:
            say(X1, yv, e["place"], color="#5b6770", ha="right")
        if note:
            say(XR, yv, note, color="#9a3412" if e["protein_word"] == "different" else "#5b6770")
    # heads
    say(X0 - 3.0, 3.0, "%d of %d leaves of tree %s; clade with %d of the %d %s that have a leaf" % (n["leaves_shown"], n["leaves_tree"], res["tree_id"], n["declared_in_clade"], n["declared_in_tree"], set_label),
        fontsize=S.FS_TITLE, fontweight="bold")
    yy = 6.4
    for t in banner_lines:
        say(X0 - 3.0, yy, t, color="#9a3412", fontsize=S.FS_MIN, fontweight="bold")
        yy += 2.6
    say(X0 - 3.0, yy, "Root: %s, for display only; no root is chosen. Domain calls: %s." % ("as stored in the tree file" if res["root_edge"] is None else "on branch %s-%s" % tuple(res["root_edge"]), res["call_basis"].replace("_", " ")))
    for xh, t in ((XG + 1.0, "tree group"), (XU + 0.9, "declared set")):
        say(xh, HEAD - 0.8, t, rotation=90, va="bottom", ha="center")
    say(XL, HEAD - 1.6, "gene copy")
    ax_y = HEAD - 2.0
    step = S.nice_step(longest, 4)
    ax.plot([aa(0), aa(longest)], [ax_y, ax_y], color=S.NAVY, lw=S.LW_AX)
    v = 0
    while v <= longest:
        ax.plot([aa(v)] * 2, [ax_y, ax_y - 0.8], color=S.NAVY, lw=S.LW_AX)
        say(aa(v), ax_y - 1.2, "%d" % v, ha="center", va="bottom")
        v += int(step)
    say(aa(longest) + 1.5, ax_y - 1.2, "protein residue", va="bottom")
    if n["rows_outside"]:
        say(X0 - 3.0, y(nt) - row_mm / 2 - 2.0, "%d of the %d %s are not in this clade" % (n["rows_outside"], n["declared"], set_label), fontweight="bold")
    # scale and keys
    unit = S.nice_step(depth, 4)
    ks = y(len(sh) - 1) + row_mm / 2 + 3.0
    ax.plot([X0, X0 + unit / depth * (X1 - X0)], [ks, ks], color=S.NAVY, lw=0.8)
    say(X0, ks + 1.9, "%g substitutions per site" % unit)
    x = S.swatch(fig, XL, ks - 1.6, S.GAR, S.SPECIES_TEXT["Gar"] + " (Gar) %d" % n["gar"], fs=S.FS_MIN)
    x = S.swatch(fig, x, ks - 1.6, S.MAC, S.SPECIES_TEXT["Mac"] + " (Mac) %d" % n["mac"], fs=S.FS_MIN)
    S.swatch(fig, x, ks - 1.6, S.GREY_OUT, "other species %d (triangle: collapsed clade)" % n["other"], fs=S.FS_MIN)
    x = XL
    for acc in sorted(used, key=lambda a: (list(DOMAIN_COLOURS).index(a) if a in DOMAIN_COLOURS else 99, a)):
        x = S.swatch(fig, x, ks + 1.3, DOMAIN_COLOURS.get(acc, OTHER_DOMAIN), acc.replace("_", " "), fs=S.FS_MIN, ec="#b9a27e" if acc in BACKGROUND_DOMAINS else "none")
    S.swatch(fig, x, ks + 1.3, "white", "not assessed", ec=S.MUTED, hatch="/////", fs=S.FS_MIN)
    x = S.swatch(fig, XL, ks + 4.2, S.TEAL, "tree group", fs=S.FS_MIN)
    x = S.swatch(fig, x, ks + 4.2, S.ORANGE, "residual group (may hold more than one ancestral gene)", ec="white", hatch="//////", fs=S.FS_MIN)
    S.swatch(fig, x, ks + 4.2, "white", "single-copy group", ec=S.TEAL, fs=S.FS_MIN)
    ax.plot([X0 + 0.4], [ks + 5.2], "o", ms=2.0, mfc=S.NAVY, mec=S.NAVY, mew=0.3)
    say(X0 + 1.6, ks + 5.2, "SH-aLRT ≥ 80 and UFBoot ≥ 95")
    ax.plot([X0 + 0.4], [ks + 8.1], "o", ms=2.0, mfc="white", mec=S.NAVY, mew=0.35)
    say(X0 + 1.6, ks + 8.1, "below that, UFBoot ≥ 70")
    ax.plot([XL + 1.0], [ks + 8.1], "s", ms=2.6, mfc=S.NAVY, mec=S.NAVY, mew=0)
    say(XL + 2.7, ks + 8.1, "declared set: %s" % set_label)
    for i, t in enumerate(key_lines):
        say(X0 - 3.0, ks + 11.4 + 2.6 * i, t)
    check_page(fig)
    return fig, dict(marks)


def render(a_leaves, a_nodes, tree_id, a_architecture, a_instances, call_basis, declared, set_label, out, share=0.85, root_edge=None, dpi=None, row_mm=2.45,
           tree_proteins=None, searched_proteins=None, guard=""):
    """tables -> <out>.png, .pdf, _LEAF_STATE.tsv, _VALUES_SHOWN.tsv, _AUDIT.tsv and the GUARD_ sidecars. guard: configuration of the
    identity guard ("" = search for weave_guard.json, "none" = a raw page)"""
    paths = [a_leaves, a_nodes, a_architecture, a_instances]
    R = [LM.read_table(p) for p in paths]
    checks = protein_check([r for r in R[0] if r["tree_id"] == tree_id], architecture_index(R[2], call_basis), tree_proteins, searched_proteins)
    res = build(R[0], R[1], tree_id, R[2], R[3], call_basis, declared, share, root_edge, checks)
    page = WG.Page(os.path.dirname(os.path.abspath(out)), guard)
    resolve_labels(res, page)
    prov = provisional(paths)
    head = prov + ["tiptracks %s; tree %s; call basis %s; declared set: %s (%d copies)" % (VERSION, tree_id, call_basis, set_label, len(declared))] + ["input %s md5 %s" % (os.path.basename(p), LM._md5(p)) for p in paths]
    states = leaf_states(tree_id, res["leaves"], res["arch"], call_basis, dict(leaves=os.path.basename(a_leaves), architecture=os.path.basename(a_architecture)), checks)
    for p in sorted(set((tree_proteins or {}).values()) | set((searched_proteins or {}).values())):
        head.append("input %s md5 %s" % (os.path.basename(p), LM._md5(p)))
    head.append("guard: " + page.mark)
    top_lines = ([page.banner] if page.banner else []) + (["PROVISIONAL tree: method validation on an unfrozen catalogue, not family counts."] if prov else [])
    key_lines = list(page.key) + (["Proteins of the tree and of the domain search were not compared."] if not tree_proteins else [])
    fig, marks = draw(res, set_label, top_lines, row_mm, key_lines=key_lines)
    files = S.save(fig, out, dpi=dpi or S.DPI)
    import matplotlib.pyplot as plt
    plt.close(fig)
    files.append(LM.write_table(out + "_LEAF_STATE.tsv", states, LEAF_STATE_COLS, head + ["kind observed only; no state is reconstructed at an inner node"]))
    files.append(LM.write_table(out + "_VALUES_SHOWN.tsv", res["shown"], SHOWN_COLS, head))
    audit = [dict(item=k, value=v) for k, v in res["n"].items() if k != "kinds"] + [dict(item="leaves by group kind: " + k, value=v) for k, v in sorted(res["n"]["kinds"].items())]
    audit += [dict(item="display root", value="as stored" if root_edge is None else "%s-%s" % tuple(root_edge), detail="no root is chosen"),
              dict(item="clade rule", value=share, detail="smallest clade with at least this share of the declared copies that have a leaf"),
              dict(item="support of the branch above the clade", value="%s / %s" % res["support"], detail="SH-aLRT / UFBoot"),
              dict(item="support marks drawn", value="%d filled, %d open" % (marks.get("filled", 0), marks.get("open", 0)))]
    audit += [dict(item="declared copy outside the clade", value=e["copy_id"], detail=e["place"]) for e in res["shown"] if "place" in e]
    audit += [dict(item="protein of the leaf and of the domain search: " + w, value=sum(c[0] == w for c in checks.values()), detail="leaves of the tree") for w in ("same", "different", "not checked")]
    audit += [dict(item="different protein", value=k, detail=c[1]) for k, c in sorted(checks.items()) if c[0] == "different"]
    files.append(LM.write_table(out + "_AUDIT.tsv", audit, AUDIT_COLS, head))
    labels = [(e["object_key"], e["label"], "") for e in res["shown"] if e["object_key"]]
    files += page.export(os.path.basename(out), files, labels, [("declared set", set_label)] + [("key", t) for t in key_lines])
    return dict(files=files, n=res["n"], res=res, states=states, mark=page.mark)
