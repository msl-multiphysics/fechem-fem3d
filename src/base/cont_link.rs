use crate::base::vars::Variables;
use std::collections::{HashMap, HashSet};

/// Slave-master equality link for a scalar domain unknown.
#[derive(Clone, Copy, Debug, Default)]
pub struct SclNodeLink {
    pub slave_id: usize,   // scl_dom id
    pub slave_nid: usize,  // local node on slave domain
    pub master_id: usize,  // scl_dom id
    pub master_nid: usize, // local node on master domain
}

/// Slave-master equality link for a vector domain unknown.
#[derive(Clone, Copy, Debug, Default)]
pub struct VecNodeLink {
    pub slave_id: usize,   // vec_dom id
    pub slave_nid: usize,  // local node on slave domain
    pub master_id: usize,  // vec_dom id
    pub master_nid: usize, // local node on master domain
}

// union-find keyed by (field_id, local_nid)
struct UnionFind {
    parent: HashMap<(usize, usize), (usize, usize)>,
}

impl UnionFind {
    fn new() -> UnionFind {
        UnionFind { parent: HashMap::new() }
    }

    fn find(&mut self, key: (usize, usize)) -> (usize, usize) {
        if !self.parent.contains_key(&key) {
            self.parent.insert(key, key);
            return key;
        }
        let p = self.parent[&key];
        if p != key {
            let root = self.find(p);
            self.parent.insert(key, root);
            root
        } else {
            key
        }
    }

    fn union(&mut self, a: (usize, usize), b: (usize, usize)) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra != rb {
            // deterministic parent: smaller (field_id, nid) wins
            if ra < rb {
                self.parent.insert(rb, ra);
            } else {
                self.parent.insert(ra, rb);
            }
        }
    }

    fn groups(&mut self) -> HashMap<(usize, usize), Vec<(usize, usize)>> {
        let keys: Vec<(usize, usize)> = self.parent.keys().copied().collect();
        let mut groups: HashMap<(usize, usize), Vec<(usize, usize)>> = HashMap::new();
        for key in keys {
            let root = self.find(key);
            groups.entry(root).or_default().push(key);
        }
        groups
    }
}

/// Build scalar continuity links from registered interfaces.
/// `field_by_dom` maps domain id -> scl_dom unknown id for this field.
/// Prefers already-Dirichlet nodes as masters; skips Dirichlet slaves.
pub fn build_scl_cont_links(
    vars: &Variables,
    itf_ids: &[usize],
    field_by_dom: &HashMap<usize, usize>,
) -> Vec<SclNodeLink> {
    let mut uf = UnionFind::new();

    for &itf_id in itf_ids {
        let itf = &vars.itf[itf_id];
        let fld1 = field_by_dom[&itf.dom1_id];
        let fld2 = field_by_dom[&itf.dom2_id];
        for itf_nid in 0..itf.num_node {
            let nid1 = itf.node_itf_dom1_id[itf_nid];
            let nid2 = itf.node_itf_dom2_id[itf_nid];
            uf.union((fld1, nid1), (fld2, nid2));
        }
    }

    let groups = uf.groups();
    let mut links = Vec::new();
    let mut seen: HashSet<(usize, usize)> = HashSet::new();

    for (_root, mut members) in groups {
        if members.len() < 2 {
            continue;
        }
        members.sort();

        // prefer Dirichlet nodes as master
        let mut dir_members: Vec<(usize, usize)> = members.iter().copied()
            .filter(|&(fid, nid)| vars.scl_dom[fid].node_dir[nid])
            .collect();
        dir_members.sort();

        let master = if !dir_members.is_empty() {
            dir_members[0]
        } else {
            members[0]
        };

        for &(fid, nid) in &members {
            if (fid, nid) == master {
                continue;
            }
            // already Dirichlet: leave prescribed; do not override with equality
            if vars.scl_dom[fid].node_dir[nid] {
                continue;
            }
            if !seen.insert((fid, nid)) {
                continue;
            }
            links.push(SclNodeLink {
                slave_id: fid,
                slave_nid: nid,
                master_id: master.0,
                master_nid: master.1,
            });
        }
    }

    links
}

/// Build vector continuity links from registered interfaces.
/// `field_by_dom` maps domain id -> vec_dom unknown id for this field.
pub fn build_vec_cont_links(
    vars: &Variables,
    itf_ids: &[usize],
    field_by_dom: &HashMap<usize, usize>,
) -> Vec<VecNodeLink> {
    let mut uf = UnionFind::new();

    for &itf_id in itf_ids {
        let itf = &vars.itf[itf_id];
        let fld1 = field_by_dom[&itf.dom1_id];
        let fld2 = field_by_dom[&itf.dom2_id];
        for itf_nid in 0..itf.num_node {
            let nid1 = itf.node_itf_dom1_id[itf_nid];
            let nid2 = itf.node_itf_dom2_id[itf_nid];
            uf.union((fld1, nid1), (fld2, nid2));
        }
    }

    let groups = uf.groups();
    let mut links = Vec::new();
    let mut seen: HashSet<(usize, usize)> = HashSet::new();

    for (_root, mut members) in groups {
        if members.len() < 2 {
            continue;
        }
        members.sort();

        let mut dir_members: Vec<(usize, usize)> = members.iter().copied()
            .filter(|&(fid, nid)| vars.vec_dom[fid].node_dir[nid])
            .collect();
        dir_members.sort();

        let master = if !dir_members.is_empty() {
            dir_members[0]
        } else {
            members[0]
        };

        for &(fid, nid) in &members {
            if (fid, nid) == master {
                continue;
            }
            if vars.vec_dom[fid].node_dir[nid] {
                continue;
            }
            if !seen.insert((fid, nid)) {
                continue;
            }
            links.push(VecNodeLink {
                slave_id: fid,
                slave_nid: nid,
                master_id: master.0,
                master_nid: master.1,
            });
        }
    }

    links
}

/// Clear continuity slave metadata on all scalar domain fields.
pub fn clear_scl_slaves(vars: &mut Variables) {
    for scldom in vars.scl_dom.iter_mut() {
        scldom.clear_cont();
    }
}

/// Clear continuity slave metadata on all vector domain fields.
pub fn clear_vec_slaves(vars: &mut Variables) {
    for vecdom in vars.vec_dom.iter_mut() {
        vecdom.clear_cont();
    }
}

/// Mark scalar slave nodes with master row redirection metadata.
pub fn mark_scl_slaves(vars: &mut Variables, links: &[SclNodeLink]) {
    for link in links {
        let slave = &mut vars.scl_dom[link.slave_id];
        slave.node_cont[link.slave_nid] = true;
        slave.node_cont_scl[link.slave_nid] = link.master_id;
        slave.node_cont_nid[link.slave_nid] = link.master_nid;
    }
}

/// Mark vector slave nodes with master row redirection metadata.
pub fn mark_vec_slaves(vars: &mut Variables, links: &[VecNodeLink]) {
    for link in links {
        let slave = &mut vars.vec_dom[link.slave_id];
        slave.node_cont[link.slave_nid] = true;
        slave.node_cont_vec[link.slave_nid] = link.master_id;
        slave.node_cont_nid[link.slave_nid] = link.master_nid;
    }
}
