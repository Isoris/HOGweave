"""Query the per-copy correspondence table (correspondence.sqlite written by `build`): by gene id, by copy id, by interval.

    from multispecies.query import Correspondence
    q = Correspondence("E:/_WL68_work/out_fclahyb_17sp/correspondence.sqlite")
    q.by_gene("LOC128520615")                       # rows of the copies of that gene id (every genome that has it)
    q.by_interval("C_gar_LG01", 4787405, 4967032)   # 0-based half-open; copies that overlap the interval
    q.partners("Gar:LOC128520615")                  # the copy, then the copies of its slot, its HOG at the focus node, its pangene entry

Coordinates are 0-based half-open. A partner row is a correspondence candidate, never an orthology statement on its own."""
import sqlite3

from .engine import COPY_COLS


def _is_id(v):
    return bool(v) and not str(v).startswith(("none", "not ", "no "))


class Correspondence:
    def __init__(self, db_path):
        self.db = sqlite3.connect("file:%s?mode=ro" % db_path.replace("\\", "/"), uri=True)
        self.db.row_factory = sqlite3.Row
        self.meta = dict(self.db.execute("SELECT key, value FROM meta").fetchall())

    def close(self):
        self.db.close()

    def _q(self, where, args=(), order='contig, start0'):
        cur = self.db.execute("SELECT * FROM copies WHERE %s ORDER BY %s" % (where, order), args)
        return [dict(r) for r in cur]

    def by_copy(self, copy_id):
        return self._q("copy_id = ?", (copy_id,))

    def by_gene(self, gene_id):
        """gene id (LOC...), copy id (<genome>:<gene>), protein id of the HOG run or GENESPACE id"""
        rows = self._q("gene_id = ? OR copy_id = ? OR genespace_id = ?", (gene_id, gene_id, gene_id))
        if not rows:
            rows = self._q("protein_id = ? OR protein_id LIKE ? OR protein_id LIKE ? OR protein_id LIKE ?",
                           (gene_id, gene_id + "; %", "%; " + gene_id, "%; " + gene_id + "; %"))
        return rows

    def by_interval(self, contig, start0, end, genome=None, contained=False):
        """copies that overlap [start0, end) on a contig (contained=True: copies inside the interval only)"""
        start0, end = int(start0), int(end)
        if start0 < 0 or end <= start0:
            raise ValueError("not a 0-based half-open interval: [%d, %d)" % (start0, end))
        w = 'contig = ? AND start0 >= ? AND "end" <= ?' if contained else 'contig = ? AND "end" > ? AND start0 < ?'
        a = [contig, start0, end]
        if genome:
            w += " AND genome = ?"; a.append(genome)
        return self._q(w, a)

    def partners(self, copy_id, relations=("same_slot", "same_hog_focus", "same_pangene")):
        """[(relation, row)]: 'self', then the other copies by the closest relation they share with the copy (each copy once)"""
        me = self.by_copy(copy_id)
        if not me:
            return []
        me = me[0]
        out, seen = [("self", me)], {me["copy_id"]}
        for rel, col in (("same_slot", "slot_id"), ("same_hog_focus", "hog_focus"), ("same_pangene", "pg_ref_id")):
            if rel not in relations or not _is_id(me[col]) or ";" in str(me[col]):
                continue
            for r in self._q('"%s" = ?' % col, (me[col],), "genome, contig, start0"):
                if r["copy_id"] not in seen:
                    seen.add(r["copy_id"]); out.append((rel, r))
        return out

    def state_counts(self, genome=None):
        if genome:
            cur = self.db.execute("SELECT state, COUNT(*) FROM copies WHERE genome = ? GROUP BY state", (genome,))
        else:
            cur = self.db.execute("SELECT state, COUNT(*) FROM copies GROUP BY state")
        return dict(cur.fetchall())


def parse_region(text):
    """'contig:start0-end' (0-based half-open) -> (contig, start0, end); commas in the numbers are accepted"""
    contig, sep, rng = text.rpartition(":")
    a, sep2, b = rng.replace(",", "").partition("-")
    if not sep or not sep2:
        raise ValueError("region must be contig:start0-end (0-based half-open): %r" % text)
    return contig, int(a), int(b)
