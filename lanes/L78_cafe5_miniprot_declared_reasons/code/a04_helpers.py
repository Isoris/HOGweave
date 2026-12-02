"""shared helper: node table (node id, parent, branch length, tip name, tips below) from the first tree of a CAFE5 *_asr.tre"""
import re
import pandas as pd
import l78tree as T


def asr_nodes(path):
    txt = open(path).read()
    nw = re.search(r"TREE\s+\S+\s*=\s*(\(.*?;)", txt).group(1)
    t = T.parse(re.sub(r"(<\d+>)\*?_[0-9]+", r"\1", nw))
    rows = []
    for n in t.nodes():
        nid = re.search(r"<\d+>", n.name).group(0)
        tips = sorted(re.sub(r"<\d+>$", "", x.name) for x in n.tips())
        name = re.sub(r"<\d+>$", "", n.name) if n.is_tip() else ""
        par = re.search(r"<\d+>", n.parent.name).group(0) if n.parent is not None else ""
        rows.append(dict(node=nid, parent=par, branch_length=n.length if n.parent is not None else 0.0, name=name, tips=";".join(tips),
                         n_tips=len(tips), is_tip=n.is_tip()))
    return pd.DataFrame(rows)
