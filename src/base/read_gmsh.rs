//! Gmsh ASCII mesh reader for **format 4.1** (linear 3D elements).
//! Supported element types: 2 (triangle), 3 (quad), 4 (tet), 5 (hex).

use crate::base::error::FEChemError;
use crate::base::mesh::Mesh;
use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;

const CALLER: &str = "Mesh::new";

pub fn read_gmsh_mesh(file_path: &str) -> Result<Mesh, FEChemError> {
    let text = fs::read_to_string(Path::new(file_path)).map_err(|e| FEChemError::MeshFileRead {
        caller: CALLER.to_string(),
        file_path: file_path.to_string(),
        source: e,
    })?;

    let raw = scan_gmsh_sections(&text)?;
    if raw.major_version != 4 {
        return Err(FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: format!(
                "unsupported Gmsh major version {} (need 4.x; got {:?})",
                raw.major_version, raw.version_string
            ),
        });
    }

    let parsed = parse_from_sections_v4(&raw)?;
    assemble_mesh(parsed)
}

struct RawGmshSections<'a> {
    major_version: u32,
    version_string: String,
    entities: Option<Vec<&'a str>>,
    nodes: Vec<&'a str>,
    elements: Vec<&'a str>,
}

fn scan_gmsh_sections(text: &str) -> Result<RawGmshSections<'_>, FEChemError> {
    let mut version_string = String::new();
    let mut entities_block: Option<Vec<&str>> = None;
    let mut nodes_block: Option<Vec<&str>> = None;
    let mut elements_block: Option<Vec<&str>> = None;

    let mut lines = text.lines().map(|l| l.trim()).filter(|l| !l.is_empty());

    while let Some(line) = lines.next() {
        match line {
            "$MeshFormat" => {
                let fmt = lines.next().ok_or_else(|| FEChemError::InvalidGmsh {
                    caller: CALLER.to_string(),
                    message: "unexpected EOF in $MeshFormat".to_string(),
                })?;
                version_string = fmt.split_whitespace().next().unwrap_or("").to_string();
                while let Some(l) = lines.next() {
                    if l == "$EndMeshFormat" {
                        break;
                    }
                }
            }
            "$PhysicalNames" => {
                while let Some(l) = lines.next() {
                    if l == "$EndPhysicalNames" {
                        break;
                    }
                }
            }
            "$Entities" => {
                let mut buf = Vec::new();
                while let Some(l) = lines.next() {
                    if l == "$EndEntities" {
                        break;
                    }
                    buf.push(l);
                }
                entities_block = Some(buf);
            }
            "$Nodes" => {
                let mut buf = Vec::new();
                while let Some(l) = lines.next() {
                    if l == "$EndNodes" {
                        break;
                    }
                    buf.push(l);
                }
                nodes_block = Some(buf);
            }
            "$Elements" => {
                let mut buf = Vec::new();
                while let Some(l) = lines.next() {
                    if l == "$EndElements" {
                        break;
                    }
                    buf.push(l);
                }
                elements_block = Some(buf);
            }
            _ => {}
        }
    }

    let major_version = version_string
        .split('.')
        .next()
        .and_then(|s| s.parse::<u32>().ok())
        .unwrap_or(0);

    let nodes = nodes_block.ok_or_else(|| FEChemError::InvalidGmsh {
        caller: CALLER.to_string(),
        message: "missing $Nodes section".to_string(),
    })?;
    let elements = elements_block.ok_or_else(|| FEChemError::InvalidGmsh {
        caller: CALLER.to_string(),
        message: "missing $Elements section".to_string(),
    })?;

    Ok(RawGmshSections {
        major_version,
        version_string,
        entities: entities_block,
        nodes,
        elements,
    })
}

struct ParsedGmsh {
    vert_x: Vec<f64>,
    vert_y: Vec<f64>,
    vert_z: Vec<f64>,
    /// Each 3D cell: vertex indices and raw physical tag from file.
    volumes: Vec<(Vec<usize>, i32)>,
    /// Each 2D surface cell: ordered CCW vertex indices and raw physical tag from file.
    surfaces: Vec<(Vec<usize>, i32)>,
}

fn parse_from_sections_v4(raw: &RawGmshSections<'_>) -> Result<ParsedGmsh, FEChemError> {
    let entities = raw
        .entities
        .as_ref()
        .ok_or_else(|| FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: "MSH4 file missing $Entities section (required for physical groups)"
                .to_string(),
        })?;

    let (surface_phys, volume_phys) = parse_entities_v4(entities)?;
    let (vert_x, vert_y, vert_z, tag_to_vid) = parse_nodes_v4(&raw.nodes)?;
    let (volumes, surfaces) =
        parse_elements_v4(&raw.elements, &tag_to_vid, &surface_phys, &volume_phys)?;

    if volumes.is_empty() {
        return Err(FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: "no 3D volume elements (entityDim 3, types 4 or 5) found".to_string(),
        });
    }

    Ok(ParsedGmsh {
        vert_x,
        vert_y,
        vert_z,
        volumes,
        surfaces,
    })
}

/// `$Entities`: map surface / volume Gmsh entity tags to a representative physical tag (minimum tag if several).
fn parse_entities_v4(block: &[&str]) -> Result<(HashMap<i32, i32>, HashMap<i32, i32>), FEChemError> {
    if block.is_empty() {
        return Ok((HashMap::new(), HashMap::new()));
    }

    let mut it = block[0].split_whitespace();
    let n_points: usize =
        it.next()
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: format!("$Entities: invalid header {:?}", block.get(0)),
            })?;
    let n_curves: usize =
        it.next()
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: "$Entities: missing curve count".to_string(),
            })?;
    let n_surfaces: usize =
        it.next()
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: "$Entities: missing surface count".to_string(),
            })?;
    let n_volumes: usize = it.next().and_then(|s| s.parse().ok()).unwrap_or(0);

    let mut line_idx = 1usize;
    for _ in 0..n_points {
        line_idx += 1;
        if line_idx > block.len() {
            return Err(FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: "$Entities: truncated point block".to_string(),
            });
        }
    }

    for _ in 0..n_curves {
        line_idx += 1;
        if line_idx > block.len() {
            return Err(FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: "$Entities: truncated curve block".to_string(),
            });
        }
    }

    let mut surface_phys = HashMap::new();
    for _ in 0..n_surfaces {
        let line = block
            .get(line_idx)
            .ok_or_else(|| FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: "$Entities: truncated surface block".to_string(),
            })?;
        let (tag, phys) = parse_entity_line_phys_tag(line)?;
        surface_phys.insert(tag, phys);
        line_idx += 1;
    }

    let mut volume_phys = HashMap::new();
    for _ in 0..n_volumes {
        let line = block
            .get(line_idx)
            .ok_or_else(|| FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: "$Entities: truncated volume block".to_string(),
            })?;
        let (tag, phys) = parse_entity_line_phys_tag(line)?;
        volume_phys.insert(tag, phys);
        line_idx += 1;
    }

    Ok((surface_phys, volume_phys))
}

fn parse_entity_line_phys_tag(line: &str) -> Result<(i32, i32), FEChemError> {
    let tokens: Vec<&str> = line.split_whitespace().collect();
    if tokens.len() < 8 {
        return Err(FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: format!("$Entities: line too short: {line}"),
        });
    }
    let tag: i32 = tokens[0].parse().map_err(|_| FEChemError::InvalidGmsh {
        caller: CALLER.to_string(),
        message: format!("$Entities: bad entity tag in {line}"),
    })?;

    let mut idx = 7usize;
    let num_phys: usize = tokens[idx].parse().map_err(|_| FEChemError::InvalidGmsh {
        caller: CALLER.to_string(),
        message: format!("$Entities: bad numPhysicalTags in {line}"),
    })?;
    idx += 1;

    let phys = if num_phys == 0 {
        0
    } else {
        if tokens.len() < idx + num_phys {
            return Err(FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: format!("$Entities: missing physical tags in {line}"),
            });
        }
        let mut pmin: i32 = i32::MAX;
        for _ in 0..num_phys {
            let p: i32 = tokens[idx].parse().map_err(|_| FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: format!("$Entities: bad physical tag in {line}"),
            })?;
            pmin = pmin.min(p);
            idx += 1;
        }
        if pmin == i32::MAX { 0 } else { pmin }
    };

    Ok((tag, phys))
}

fn parse_nodes_v4(
    block: &[&str],
) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, HashMap<i32, usize>), FEChemError> {
    if block.is_empty() {
        return Err(FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: "$Nodes section is empty".to_string(),
        });
    }

    let header: Vec<&str> = block[0].split_whitespace().collect();
    if header.len() < 4 {
        return Err(FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: format!("$Nodes MSH4: bad header {:?}", block[0]),
        });
    }
    let num_entity_blocks: usize = header[0].parse().map_err(|_| FEChemError::InvalidGmsh {
        caller: CALLER.to_string(),
        message: format!("$Nodes MSH4: bad numEntityBlocks {:?}", header[0]),
    })?;

    let mut tag_to_xyz: HashMap<i32, (f64, f64, f64)> = HashMap::new();
    let mut idx = 1usize;

    for _ in 0..num_entity_blocks {
        let h: Vec<&str> = block
            .get(idx)
            .ok_or_else(|| FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: "$Nodes MSH4: unexpected EOF in entity block header".to_string(),
            })?
            .split_whitespace()
            .collect();
        idx += 1;

        if h.len() < 4 {
            return Err(FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: format!("$Nodes MSH4: bad entity block header {:?}", h.join(" ")),
            });
        }

        let parametric: u8 = h[2].parse().map_err(|_| FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: format!("$Nodes MSH4: bad parametric flag {:?}", h[2]),
        })?;
        let num_in_block: usize = h[3].parse().map_err(|_| FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: format!("$Nodes MSH4: bad numNodesInBlock {:?}", h[3]),
        })?;

        if parametric != 0 {
            return Err(FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: "parametric Gmsh nodes (parametric=1) are not supported".to_string(),
            });
        }

        let mut tags = Vec::with_capacity(num_in_block);
        for _ in 0..num_in_block {
            let tag_line = block.get(idx).ok_or_else(|| FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: "$Nodes MSH4: EOF reading node tags".to_string(),
            })?;
            let node_tag: i32 = tag_line
                .trim()
                .parse()
                .map_err(|_| FEChemError::InvalidGmsh {
                    caller: CALLER.to_string(),
                    message: format!("$Nodes MSH4: bad node tag line {tag_line}"),
                })?;
            tags.push(node_tag);
            idx += 1;
        }

        for &node_tag in &tags {
            let coord_line = block.get(idx).ok_or_else(|| FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: "$Nodes MSH4: EOF reading node coordinates".to_string(),
            })?;
            idx += 1;
            let mut c = coord_line.split_whitespace();
            let x: f64 =
                c.next()
                    .and_then(|s| s.parse().ok())
                    .ok_or_else(|| FEChemError::InvalidGmsh {
                        caller: CALLER.to_string(),
                        message: format!("$Nodes MSH4: bad x in {coord_line}"),
                    })?;
            let y: f64 =
                c.next()
                    .and_then(|s| s.parse().ok())
                    .ok_or_else(|| FEChemError::InvalidGmsh {
                        caller: CALLER.to_string(),
                        message: format!("$Nodes MSH4: bad y in {coord_line}"),
                    })?;
            let z: f64 =
                c.next()
                    .and_then(|s| s.parse().ok())
                    .ok_or_else(|| FEChemError::InvalidGmsh {
                        caller: CALLER.to_string(),
                        message: format!("$Nodes MSH4: bad z in {coord_line}"),
                    })?;
            tag_to_xyz.insert(node_tag, (x, y, z));
        }
    }

    if idx != block.len() {
        return Err(FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: format!(
                "$Nodes MSH4: expected {} lines in section, have {}",
                idx,
                block.len()
            ),
        });
    }

    let mut pairs: Vec<(i32, f64, f64, f64)> = tag_to_xyz
        .into_iter()
        .map(|(t, (x, y, z))| (t, x, y, z))
        .collect();
    pairs.sort_by_key(|p| p.0);

    let mut tag_to_vid = HashMap::new();
    let mut vert_x = Vec::with_capacity(pairs.len());
    let mut vert_y = Vec::with_capacity(pairs.len());
    let mut vert_z = Vec::with_capacity(pairs.len());
    for (vid, (tag, x, y, z)) in pairs.into_iter().enumerate() {
        tag_to_vid.insert(tag, vid);
        vert_x.push(x);
        vert_y.push(y);
        vert_z.push(z);
    }

    Ok((vert_x, vert_y, vert_z, tag_to_vid))
}

fn msh4_element_line_node_count(elm_type: usize) -> Result<usize, FEChemError> {
    match elm_type {
        2 => Ok(3),
        3 => Ok(4),
        4 => Ok(4),
        5 => Ok(8),
        15 => Ok(1),
        _ => Err(FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: format!(
                "MSH4 element type {elm_type} is not supported (only linear types 2, 3, 4, 5 and point 15 for skipping)"
            ),
        }),
    }
}

fn parse_elements_v4(
    block: &[&str],
    tag_to_vid: &HashMap<i32, usize>,
    surface_phys: &HashMap<i32, i32>,
    volume_phys: &HashMap<i32, i32>,
) -> Result<(Vec<(Vec<usize>, i32)>, Vec<(Vec<usize>, i32)>), FEChemError> {
    if block.is_empty() {
        return Err(FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: "$Elements section is empty".to_string(),
        });
    }

    let header: Vec<&str> = block[0].split_whitespace().collect();
    if header.len() < 4 {
        return Err(FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: format!("$Elements MSH4: bad header {:?}", block[0]),
        });
    }
    let num_entity_blocks: usize = header[0].parse().map_err(|_| FEChemError::InvalidGmsh {
        caller: CALLER.to_string(),
        message: format!("$Elements MSH4: bad numEntityBlocks {:?}", header[0]),
    })?;

    let mut volumes = Vec::new();
    let mut surfaces = Vec::new();
    let mut idx = 1usize;

    for _ in 0..num_entity_blocks {
        let h: Vec<&str> = block
            .get(idx)
            .ok_or_else(|| FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: "$Elements MSH4: EOF block header".to_string(),
            })?
            .split_whitespace()
            .collect();
        idx += 1;

        if h.len() < 4 {
            return Err(FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: format!("$Elements MSH4: bad block header {:?}", h.join(" ")),
            });
        }

        let entity_dim: usize = h[0].parse().map_err(|_| FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: format!("$Elements MSH4: bad entityDim {:?}", h[0]),
        })?;
        let entity_tag: i32 = h[1].parse().map_err(|_| FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: format!("$Elements MSH4: bad entityTag {:?}", h[1]),
        })?;
        let elm_type: usize = h[2].parse().map_err(|_| FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: format!("$Elements MSH4: bad elementType {:?}", h[2]),
        })?;
        let num_elm: usize = h[3].parse().map_err(|_| FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: format!("$Elements MSH4: bad numElementsInBlock {:?}", h[3]),
        })?;

        let nn = match msh4_element_line_node_count(elm_type) {
            Ok(n) => n,
            Err(_) => {
                for _ in 0..num_elm {
                    let line = block.get(idx).ok_or_else(|| FEChemError::InvalidGmsh {
                        caller: CALLER.to_string(),
                        message: "$Elements MSH4: EOF element line".to_string(),
                    })?;
                    idx += 1;
                    let _ = line;
                }
                continue;
            }
        };

        for _ in 0..num_elm {
            let line = block.get(idx).ok_or_else(|| FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: "$Elements MSH4: EOF element line".to_string(),
            })?;
            idx += 1;

            let nums: Vec<i32> = line
                .split_whitespace()
                .filter_map(|s| s.parse().ok())
                .collect();
            if nums.len() < 1 + nn {
                return Err(FEChemError::InvalidGmsh {
                    caller: CALLER.to_string(),
                    message: format!("$Elements MSH4: short line {line}"),
                });
            }

            let node_start = 1;
            match (entity_dim, elm_type) {
                (3, 4) => {
                    let mut v = Vec::with_capacity(4);
                    for k in 0..4 {
                        let t = nums[node_start + k];
                        v.push(*tag_to_vid.get(&t).ok_or_else(|| FEChemError::InvalidGmsh {
                            caller: CALLER.to_string(),
                            message: format!("tet references unknown node tag {t}"),
                        })?);
                    }
                    let phys = volume_phys.get(&entity_tag).copied().unwrap_or(0);
                    volumes.push((v, phys));
                }
                (3, 5) => {
                    let mut v = Vec::with_capacity(8);
                    for k in 0..8 {
                        let t = nums[node_start + k];
                        v.push(*tag_to_vid.get(&t).ok_or_else(|| FEChemError::InvalidGmsh {
                            caller: CALLER.to_string(),
                            message: format!("hex references unknown node tag {t}"),
                        })?);
                    }
                    let phys = volume_phys.get(&entity_tag).copied().unwrap_or(0);
                    volumes.push((v, phys));
                }
                (2, 2) => {
                    let mut v = Vec::with_capacity(3);
                    for k in 0..3 {
                        let t = nums[node_start + k];
                        v.push(*tag_to_vid.get(&t).ok_or_else(|| FEChemError::InvalidGmsh {
                            caller: CALLER.to_string(),
                            message: format!("triangle references unknown node tag {t}"),
                        })?);
                    }
                    let phys = surface_phys.get(&entity_tag).copied().unwrap_or(0);
                    surfaces.push((v, phys));
                }
                (2, 3) => {
                    let mut v = Vec::with_capacity(4);
                    for k in 0..4 {
                        let t = nums[node_start + k];
                        v.push(*tag_to_vid.get(&t).ok_or_else(|| FEChemError::InvalidGmsh {
                            caller: CALLER.to_string(),
                            message: format!("quad references unknown node tag {t}"),
                        })?);
                    }
                    let phys = surface_phys.get(&entity_tag).copied().unwrap_or(0);
                    surfaces.push((v, phys));
                }
                (_, 15) => {}
                _ => {}
            }
        }
    }

    if idx != block.len() {
        return Err(FEChemError::InvalidGmsh {
            caller: CALLER.to_string(),
            message: format!(
                "$Elements MSH4: section line count mismatch (parsed to {}, len {})",
                idx,
                block.len()
            ),
        });
    }

    Ok((volumes, surfaces))
}

fn triangle_area_3d(
    i0: usize, i1: usize, i2: usize,
    vx: &[f64], vy: &[f64], vz: &[f64],
) -> f64 {
    let ax = vx[i1] - vx[i0];
    let ay = vy[i1] - vy[i0];
    let az = vz[i1] - vz[i0];
    let bx = vx[i2] - vx[i0];
    let by = vy[i2] - vy[i0];
    let bz = vz[i2] - vz[i0];
    let cx = ay * bz - az * by;
    let cy = az * bx - ax * bz;
    let cz = ax * by - ay * bx;
    0.5 * (cx * cx + cy * cy + cz * cz).sqrt()
}

fn face_area_3d(indices: &[usize], vx: &[f64], vy: &[f64], vz: &[f64]) -> f64 {
    if indices.len() == 3 {
        return triangle_area_3d(indices[0], indices[1], indices[2], vx, vy, vz);
    }
    let mut area = 0.0;
    for i in 1..indices.len() - 1 {
        area += triangle_area_3d(indices[0], indices[i], indices[i + 1], vx, vy, vz);
    }
    area
}


fn tet_scalar_triple_product(v: &[usize], vx: &[f64], vy: &[f64], vz: &[f64]) -> f64 {
    let ax = vx[v[1]] - vx[v[0]];
    let ay = vy[v[1]] - vy[v[0]];
    let az = vz[v[1]] - vz[v[0]];
    let bx = vx[v[2]] - vx[v[0]];
    let by = vy[v[2]] - vy[v[0]];
    let bz = vz[v[2]] - vz[v[0]];
    let cx = vx[v[3]] - vx[v[0]];
    let cy = vy[v[3]] - vy[v[0]];
    let cz = vz[v[3]] - vz[v[0]];
    ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx)
}

fn order_tet_positive_volume(v: &mut Vec<usize>, vx: &[f64], vy: &[f64], vz: &[f64]) {
    if v.len() != 4 {
        return;
    }
    if tet_scalar_triple_product(v, vx, vy, vz) < 0.0 {
        v.swap(2, 3);
    }
}

/// Map raw physical tags to consecutive region indices `0..n-1`.
fn consecutive_phys_remap(tags: &[i32]) -> HashMap<i32, usize> {
    let mut uniq: Vec<i32> = tags
        .iter()
        .copied()
        .collect::<HashSet<_>>()
        .into_iter()
        .collect();
    uniq.sort();
    uniq.iter().enumerate().map(|(i, &t)| (t, i)).collect()
}

fn assemble_mesh(parsed: ParsedGmsh) -> Result<Mesh, FEChemError> {
    let ParsedGmsh {
        vert_x,
        vert_y,
        vert_z,
        mut volumes,
        mut surfaces,
    } = parsed;

    for (v, _) in volumes.iter_mut() {
        if v.len() == 4 {
            order_tet_positive_volume(v, &vert_x, &vert_y, &vert_z);
        }
    }

    for (v, _) in surfaces.iter_mut() {
        let _ = v; // preserve node order from file (3D face orientation handled in geometry)
    }

    let num_elm3d = volumes.len();
    let mut elm3d_type = Vec::with_capacity(num_elm3d);
    let mut elm3d_node = Vec::with_capacity(num_elm3d);
    let mut elm3d_node_id = Vec::with_capacity(num_elm3d);
    let mut raw_reg3d_tags = Vec::with_capacity(num_elm3d);

    for (ci, (verts, phys)) in volumes.iter().enumerate() {
        let (elm_type, elm_node) = match verts.len() {
            4 => {
                let vol = tet_scalar_triple_product(verts, &vert_x, &vert_y, &vert_z).abs();
                if vol <= 1e-30 {
                    return Err(FEChemError::InvalidGmsh {
                        caller: CALLER.to_string(),
                        message: format!("degenerate tet element at index {ci}"),
                    });
                }
                (104, 4) // P1 tet
            }
            8 => (108, 8), // P1 hex
            n => {
                return Err(FEChemError::InvalidGmsh {
                    caller: CALLER.to_string(),
                    message: format!(
                        "unsupported 3D element with {n} nodes at index {ci} (P1 tet/hex only)"
                    ),
                });
            }
        };
        elm3d_type.push(elm_type);
        elm3d_node.push(elm_node);
        elm3d_node_id.push(verts.clone());
        raw_reg3d_tags.push(*phys);
    }

    let reg3d_remap = consecutive_phys_remap(&raw_reg3d_tags);
    let num_reg3d = reg3d_remap.len();
    let mut reg3d_elem_id: Vec<Vec<usize>> = vec![Vec::new(); num_reg3d];
    for (ei, &phys) in raw_reg3d_tags.iter().enumerate() {
        reg3d_elem_id[reg3d_remap[&phys]].push(ei);
    }

    let num_elm2d = surfaces.len();
    let mut elm2d_type = Vec::with_capacity(num_elm2d);
    let mut elm2d_node = Vec::with_capacity(num_elm2d);
    let mut elm2d_node_id = Vec::with_capacity(num_elm2d);
    let mut raw_reg2d_tags = Vec::with_capacity(num_elm2d);

    for (ci, (verts, phys)) in surfaces.iter().enumerate() {
        let area = face_area_3d(verts, &vert_x, &vert_y, &vert_z);
        if area <= 1e-30 {
            return Err(FEChemError::InvalidGmsh {
                caller: CALLER.to_string(),
                message: format!("degenerate 2D element at index {ci}"),
            });
        }
        let (elm_type, elm_node) = match verts.len() {
            3 => (13, 3), // P1 triangle
            4 => (14, 4), // P1 quad
            n => {
                return Err(FEChemError::InvalidGmsh {
                    caller: CALLER.to_string(),
                    message: format!(
                        "unsupported 2D element with {n} nodes at index {ci} (P1 tri/quad only)"
                    ),
                });
            }
        };
        elm2d_type.push(elm_type);
        elm2d_node.push(elm_node);
        elm2d_node_id.push(verts.clone());
        raw_reg2d_tags.push(*phys);
    }

    let reg2d_remap = consecutive_phys_remap(&raw_reg2d_tags);
    let num_reg2d = reg2d_remap.len();
    let mut reg2d_elem_id: Vec<Vec<usize>> = vec![Vec::new(); num_reg2d];
    for (ei, &phys) in raw_reg2d_tags.iter().enumerate() {
        reg2d_elem_id[reg2d_remap[&phys]].push(ei);
    }

    Ok(Mesh {
        num_node: vert_x.len(),
        node_x: vert_x,
        node_y: vert_y,
        node_z: vert_z,
        num_elm3d,
        num_reg3d,
        elm3d_type,
        elm3d_node,
        elm3d_node_id,
        reg3d_elem_id,
        num_elm2d,
        num_reg2d,
        elm2d_type,
        elm2d_node,
        elm2d_node_id,
        reg2d_elem_id,
    })
}

/// Write a structured box mesh (from `Mesh::new_from_bounds`) to Gmsh 4.1 ASCII format.
pub fn write_gmsh_mesh(mesh: &Mesh, file_path: &str) -> Result<(), FEChemError> {
    use std::io::Write;
    let mut file = fs::File::create(file_path).map_err(|_| FEChemError::FileWriteError {
        caller: "write_gmsh_mesh".to_string(),
        file_path: file_path.to_string(),
    })?;

    let caller = "write_gmsh_mesh";
    let write_err = || FEChemError::FileWriteError {
        caller: caller.to_string(),
        file_path: file_path.to_string(),
    };

    writeln!(file, "$MeshFormat").map_err(|_| write_err())?;
    writeln!(file, "4.1 0 8").map_err(|_| write_err())?;
    writeln!(file, "$EndMeshFormat").map_err(|_| write_err())?;

    writeln!(file, "$PhysicalNames").map_err(|_| write_err())?;
    writeln!(file, "{}", mesh.num_reg2d + mesh.num_reg3d).map_err(|_| write_err())?;
    for reg_id in 0..mesh.num_reg2d {
        writeln!(file, "2 {} \"bnd_{}\"", reg_id + 1, reg_id).map_err(|_| write_err())?;
    }
    for reg_id in 0..mesh.num_reg3d {
        writeln!(file, "3 {} \"vol_{}\"", mesh.num_reg2d + reg_id + 1, reg_id).map_err(|_| write_err())?;
    }
    writeln!(file, "$EndPhysicalNames").map_err(|_| write_err())?;

    // Minimal entity records: 6 surfaces + 1 volume (unit cube bounds).
    writeln!(file, "$Entities").map_err(|_| write_err())?;
    writeln!(file, "0 0 {} {}", mesh.num_reg2d, mesh.num_reg3d).map_err(|_| write_err())?;
    let face_bounds = [
        (0.0, 0.0, 0.0, 0.0, 1.0, 1.0), // x-
        (1.0, 0.0, 0.0, 1.0, 1.0, 1.0), // x+
        (0.0, 0.0, 0.0, 1.0, 0.0, 1.0), // y-
        (0.0, 1.0, 0.0, 1.0, 1.0, 1.0), // y+
        (0.0, 0.0, 0.0, 1.0, 1.0, 0.0), // z-
        (0.0, 0.0, 1.0, 1.0, 1.0, 1.0), // z+
    ];
    for (i, b) in face_bounds.iter().take(mesh.num_reg2d).enumerate() {
        writeln!(
            file,
            "{} {} {} {} {} {} {} 1 {}",
            i + 1, b.0, b.1, b.2, b.3, b.4, b.5, i + 1
        )
        .map_err(|_| write_err())?;
    }
    if mesh.num_reg3d > 0 {
        writeln!(file, "1 0 0 0 1 1 1 1 {}", mesh.num_reg2d + 1).map_err(|_| write_err())?;
    }
    writeln!(file, "$EndEntities").map_err(|_| write_err())?;

    // All nodes in one 3D block (entity tag 1).
    writeln!(file, "$Nodes").map_err(|_| write_err())?;
    writeln!(file, "1 {} 1 {}", mesh.num_node, mesh.num_node).map_err(|_| write_err())?;
    writeln!(file, "3 1 0 {}", mesh.num_node).map_err(|_| write_err())?;
    for tag in 1..=mesh.num_node {
        writeln!(file, "{}", tag).map_err(|_| write_err())?;
    }
    for nid in 0..mesh.num_node {
        writeln!(
            file,
            "{} {} {}",
            mesh.node_x[nid], mesh.node_y[nid], mesh.node_z[nid]
        )
        .map_err(|_| write_err())?;
    }
    writeln!(file, "$EndNodes").map_err(|_| write_err())?;

    // Elements: one block per 2D region + volume block(s).
    let num_blocks = mesh.num_reg2d + mesh.num_reg3d;
    let total_elm = mesh.num_elm2d + mesh.num_elm3d;
    writeln!(file, "$Elements").map_err(|_| write_err())?;
    writeln!(file, "{} {} 1 {}", num_blocks, total_elm, total_elm).map_err(|_| write_err())?;

    let mut elem_tag = 1usize;
    for reg_id in 0..mesh.num_reg2d {
        let elems = &mesh.reg2d_elem_id[reg_id];
        let elm_type = if mesh.elm2d_type[elems[0]] == 13 { 2 } else { 3 };
        writeln!(file, "2 {} {} {}", reg_id + 1, elm_type, elems.len()).map_err(|_| write_err())?;
        for &eid in elems {
            write!(file, "{}", elem_tag).map_err(|_| write_err())?;
            elem_tag += 1;
            for &nid in &mesh.elm2d_node_id[eid] {
                write!(file, " {}", nid + 1).map_err(|_| write_err())?;
            }
            writeln!(file).map_err(|_| write_err())?;
        }
    }
    for reg_id in 0..mesh.num_reg3d {
        let elems = &mesh.reg3d_elem_id[reg_id];
        let elm_type = if mesh.elm3d_type[elems[0]] == 104 { 4 } else { 5 };
        writeln!(file, "3 1 {} {}", elm_type, elems.len()).map_err(|_| write_err())?;
        for &eid in elems {
            write!(file, "{}", elem_tag).map_err(|_| write_err())?;
            elem_tag += 1;
            for &nid in &mesh.elm3d_node_id[eid] {
                write!(file, " {}", nid + 1).map_err(|_| write_err())?;
            }
            writeln!(file).map_err(|_| write_err())?;
        }
    }
    writeln!(file, "$EndElements").map_err(|_| write_err())?;

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{consecutive_phys_remap, read_gmsh_mesh, write_gmsh_mesh};
    use crate::base::geom_bnd::Boundary;
    use crate::base::geom_dom::Domain;
    use crate::base::mesh::Mesh;
    use std::fs;
    use std::path::Path;

    fn assert_mesh_topology(mesh: &Mesh) {
        assert_eq!(mesh.node_x.len(), mesh.num_node);
        assert_eq!(mesh.node_y.len(), mesh.num_node);
        assert_eq!(mesh.node_z.len(), mesh.num_node);
        assert_eq!(mesh.elm3d_type.len(), mesh.num_elm3d);
        assert_eq!(mesh.elm3d_node.len(), mesh.num_elm3d);
        assert_eq!(mesh.elm3d_node_id.len(), mesh.num_elm3d);
        assert_eq!(mesh.elm2d_type.len(), mesh.num_elm2d);
        assert_eq!(mesh.elm2d_node.len(), mesh.num_elm2d);
        assert_eq!(mesh.elm2d_node_id.len(), mesh.num_elm2d);
        assert_eq!(mesh.reg3d_elem_id.len(), mesh.num_reg3d);
        assert_eq!(mesh.reg2d_elem_id.len(), mesh.num_reg2d);

        let reg3d_count: usize = mesh.reg3d_elem_id.iter().map(|r| r.len()).sum();
        assert_eq!(reg3d_count, mesh.num_elm3d);

        let reg2d_count: usize = mesh.reg2d_elem_id.iter().map(|r| r.len()).sum();
        assert_eq!(reg2d_count, mesh.num_elm2d);

        for (ei, nodes) in mesh.elm3d_node_id.iter().enumerate() {
            assert_eq!(nodes.len(), mesh.elm3d_node[ei]);
            match mesh.elm3d_type[ei] {
                104 => {
                    assert_eq!(nodes.len(), 4);
                    assert_eq!(mesh.elm3d_node[ei], 4);
                }
                108 => {
                    assert_eq!(nodes.len(), 8);
                    assert_eq!(mesh.elm3d_node[ei], 8);
                }
                t => panic!("unexpected 3D element type {t} at index {ei}"),
            }
            for &nid in nodes {
                assert!(nid < mesh.num_node);
            }
        }

        for (ei, nodes) in mesh.elm2d_node_id.iter().enumerate() {
            assert_eq!(nodes.len(), mesh.elm2d_node[ei]);
            match mesh.elm2d_type[ei] {
                13 => {
                    assert_eq!(nodes.len(), 3);
                    assert_eq!(mesh.elm2d_node[ei], 3);
                }
                14 => {
                    assert_eq!(nodes.len(), 4);
                    assert_eq!(mesh.elm2d_node[ei], 4);
                }
                t => panic!("unexpected 2D element type {t} at index {ei}"),
            }
            for &nid in nodes {
                assert!(nid < mesh.num_node);
            }
        }
    }

    #[test]
    fn consecutive_phys_remap_non_contiguous() {
        let tags = vec![10, 20, 10, 30, 20];
        let remap = consecutive_phys_remap(&tags);
        assert_eq!(remap.len(), 3);
        assert_eq!(remap[&10], 0);
        assert_eq!(remap[&20], 1);
        assert_eq!(remap[&30], 2);
    }

    #[test]
    fn structured_mesh_domain_boundary() {
        let mesh = Mesh::new_from_bounds(0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 3, 3, 3).unwrap();
        assert_mesh_topology(&mesh);

        let dom = Domain::new(0, &mesh, 0).unwrap();
        assert_eq!(dom.num_elem, mesh.num_elm3d);
        for reg_id in 0..mesh.num_reg2d {
            let _bnd = Boundary::new(reg_id, &mesh, &dom, reg_id).unwrap();
        }
    }

    #[test]
    fn gmsh_roundtrip_structured_hex() {
        use std::env;

        let src = Mesh::new_from_bounds(0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2, 2, 2).unwrap();
        let path = env::temp_dir().join("fechem_fem3d_roundtrip.msh");
        let path_str = path.to_str().unwrap();
        write_gmsh_mesh(&src, path_str).unwrap();
        let mesh = read_gmsh_mesh(path_str).unwrap();

        assert_eq!(mesh.num_node, src.num_node);
        assert_eq!(mesh.num_elm3d, src.num_elm3d);
        assert_eq!(mesh.num_elm2d, src.num_elm2d);
        assert_eq!(mesh.num_reg2d, src.num_reg2d);
        assert_eq!(mesh.num_reg3d, src.num_reg3d);
        assert_mesh_topology(&mesh);

        let dom = Domain::new(0, &mesh, 0).unwrap();
        for reg_id in 0..mesh.num_reg2d {
            let _bnd = Boundary::new(reg_id, &mesh, &dom, reg_id).unwrap();
        }
        let _ = fs::remove_file(path);
    }

    #[test]
    fn gmsh_41_cube_hex_mesh() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/examples/cube_hex.msh");
        if !Path::new(path).exists() {
            let src = Mesh::new_from_bounds(0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 4, 4, 4).unwrap();
            write_gmsh_mesh(&src, path).unwrap();
        }

        let mesh = read_gmsh_mesh(path).unwrap();

        assert!(mesh.num_node > 0);
        assert!(mesh.num_elm3d > 0);
        assert_mesh_topology(&mesh);

        let dom = Domain::new(0, &mesh, 0).unwrap();
        assert_eq!(dom.num_elem, mesh.num_elm3d);
        assert!(dom.num_node > 0);

        for reg_id in 0..mesh.num_reg2d {
            let _bnd = Boundary::new(reg_id, &mesh, &dom, reg_id).unwrap();
        }
    }
}
