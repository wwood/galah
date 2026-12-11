use std;
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::sync::Mutex;

use crate::sorted_pair_genome_distance_cache::SortedPairGenomeDistanceCache;
use crate::ClusterDistanceFinder;
use crate::PreclusterDistanceFinder;

use disjoint::DisjointSetVec;
use rayon::prelude::*;

/// Given a list of genomes, return them clustered. Use preclusterer for first pass
/// analysis, then clusterer as the actual threshold.
///
/// When `reference_genomes` is given, `genomes` (which are assumed to already include the
/// reference genomes themselves, per the existing calling convention) are *not* required to be
/// pre-dereplicated amongst themselves first (unless `dereplicate_input_genomes_first` is set to
/// `false`): the non-reference genomes are dereplicated amongst themselves here, and only the
/// resulting representative(s) are then matched against the reference genomes - see
/// `cluster_query_genomes_then_match_to_references`. Setting `dereplicate_input_genomes_first` to
/// `false` restores the older behaviour, where every non-reference genome is compared directly
/// against the reference set and near-duplicate non-reference genomes are never merged first.
pub fn cluster<P: PreclusterDistanceFinder, C: ClusterDistanceFinder + std::marker::Sync>(
    genomes: &[&str],
    preclusterer: &P,
    clusterer: &C,
    cluster_contigs: bool,
    contig_names: Option<&[&str]>,
    reference_genomes: Option<&[&str]>,
    dereplicate_input_genomes_first: bool,
) -> Vec<Vec<usize>> {
    clusterer.initialise();

    // There may be nothing to cluster e.g. when no genomes passed the quality
    // thresholds. Return early rather than doing pointless work and then
    // failing when there are no preclusters.
    let num_to_cluster = if cluster_contigs {
        contig_names.map_or(0, |c| c.len())
    } else {
        genomes.len()
    };
    if num_to_cluster == 0 {
        warn!(
            "No {} to cluster, so no clusters will be output",
            if cluster_contigs {
                "contigs"
            } else {
                "genomes"
            }
        );
        return vec![];
    }

    match reference_genomes {
        Some(ref_genomes) if !ref_genomes.is_empty() => {
            let preclusterer_name = preclusterer.method_name();
            if dereplicate_input_genomes_first {
                cluster_query_genomes_then_match_to_references(
                    genomes,
                    preclusterer,
                    clusterer,
                    ref_genomes,
                )
            } else {
                // Restores the pre-existing (single-phase) behaviour: every non-reference
                // genome is compared directly against the reference set, with no
                // dereplication amongst themselves first.
                let preclusterer_cache =
                    preclusterer.distances_with_references(genomes, ref_genomes);
                cluster_from_precomputed_distances(
                    genomes,
                    clusterer,
                    false,
                    None,
                    preclusterer_name,
                    preclusterer_cache,
                )
            }
        }
        _ => {
            let preclusterer_name = preclusterer.method_name();
            if cluster_contigs && preclusterer_name == "finch" {
                panic!("{} does not support contig comparisons.", preclusterer_name);
            }
            let preclusterer_cache = if cluster_contigs {
                preclusterer.distances_contigs(genomes, contig_names.unwrap())
            } else {
                preclusterer.distances(genomes)
            };
            cluster_from_precomputed_distances(
                genomes,
                clusterer,
                cluster_contigs,
                contig_names,
                preclusterer_name,
                preclusterer_cache,
            )
        }
    }
}

/// Cluster `genomes` against `reference_genomes` in two phases:
///
/// 1. The non-reference genomes within `genomes` are dereplicated amongst themselves (exactly
///    as if no references had been given at all), producing one representative per group.
/// 2. Only those representative(s) - not every non-reference genome - are then matched against
///    `reference_genomes`, using the existing reference-matching algorithm unchanged.
///
/// Every original non-reference genome ends up in whichever final cluster its own phase-1
/// representative was placed in during phase 2. This means callers no longer need to
/// pre-dereplicate their input genomes themselves before combining them with references (the
/// previously-documented two-step `galah cluster` workflow is now automatic in one call), and
/// phase 2 only ever has to compare a handful of representatives against the reference set
/// rather than every input genome.
fn cluster_query_genomes_then_match_to_references<
    P: PreclusterDistanceFinder,
    C: ClusterDistanceFinder + std::marker::Sync,
>(
    genomes: &[&str],
    preclusterer: &P,
    clusterer: &C,
    reference_genomes: &[&str],
) -> Vec<Vec<usize>> {
    let ref_set: HashSet<&str> = reference_genomes.iter().copied().collect();

    // Preserve relative order (which may encode a quality-based ranking already applied by the
    // caller) when splitting into query (non-reference) vs reference genomes.
    let mut query_genomes: Vec<&str> = Vec::new();
    let mut query_original_indices: Vec<usize> = Vec::new();
    for (i, g) in genomes.iter().enumerate() {
        if !ref_set.contains(*g) {
            query_genomes.push(*g);
            query_original_indices.push(i);
        }
    }

    if query_genomes.is_empty() {
        return vec![];
    }

    let preclusterer_name = preclusterer.method_name();

    // Phase 1: dereplicate the query genomes amongst themselves, ignoring references entirely.
    info!(
        "Dereplicating {} input genome(s) amongst themselves before matching against {} reference genome(s) ..",
        query_genomes.len(),
        reference_genomes.len()
    );
    let phase1_preclusterer_cache = preclusterer.distances(&query_genomes);
    let phase1_clusters = cluster_from_precomputed_distances(
        &query_genomes,
        clusterer,
        false,
        None,
        preclusterer_name,
        phase1_preclusterer_cache,
    );
    // The representative of each cluster is always pushed first - see
    // `find_precluster_cluster_memberships` below.
    let phase1_reps: Vec<&str> = phase1_clusters
        .iter()
        .map(|c| query_genomes[c[0]])
        .collect();

    // Phase 2: match only the phase-1 representative(s) against the reference genomes, using
    // the same reference-matching algorithm as before.
    info!(
        "Found {} representative(s) amongst the {} input genome(s); matching these against the {} reference genome(s) ..",
        phase1_reps.len(),
        query_genomes.len(),
        reference_genomes.len()
    );
    // Preserve `genomes`' original relative order (which may encode a quality-based ranking,
    // e.g. a higher-quality query genome sorted ahead of a lower-quality reference) rather than
    // forcing references first - `find_precluster_cluster_representatives` treats the earliest
    // index in a precluster as the default representative, so getting this order wrong could
    // silently flip which genome (reference or query) wins as representative.
    let phase1_rep_set: HashSet<&str> = phase1_reps.iter().copied().collect();
    let mut phase2_genomes: Vec<&str> =
        Vec::with_capacity(reference_genomes.len() + phase1_reps.len());
    for g in genomes.iter() {
        if ref_set.contains(*g) || phase1_rep_set.contains(g) {
            phase2_genomes.push(*g);
        }
    }

    let phase2_preclusterer_cache =
        preclusterer.distances_with_references(&phase2_genomes, reference_genomes);
    let phase2_clusters = cluster_from_precomputed_distances(
        &phase2_genomes,
        clusterer,
        false,
        None,
        preclusterer_name,
        phase2_preclusterer_cache,
    );

    // Expand phase-2 clusters back out: every phase-1 representative that ended up in a
    // phase-2 cluster pulls its whole phase-1 group along with it (in original-index terms),
    // all under whichever genome phase 2 chose as the final representative.
    let genome_to_original_index: HashMap<&str, usize> =
        genomes.iter().enumerate().map(|(i, g)| (*g, i)).collect();
    let phase1_rep_to_cluster_index: HashMap<&str, usize> = phase1_reps
        .iter()
        .enumerate()
        .map(|(cluster_index, rep)| (*rep, cluster_index))
        .collect();

    phase2_clusters
        .into_iter()
        .map(|phase2_cluster| {
            let mut expanded: Vec<usize> = Vec::with_capacity(phase2_cluster.len());
            for phase2_index in phase2_cluster {
                let g = phase2_genomes[phase2_index];
                match phase1_rep_to_cluster_index.get(g) {
                    Some(&phase1_cluster_index) => {
                        for &within_phase1_index in &phase1_clusters[phase1_cluster_index] {
                            expanded.push(query_original_indices[within_phase1_index]);
                        }
                    }
                    None => expanded.push(genome_to_original_index[g]),
                }
            }
            expanded
        })
        .collect()
}

/// Shared clustering core: given a precomputed preclustering distance cache, partition it into
/// preclusters and find/assign representatives within each. Used for the plain (no-reference)
/// path directly, and internally by both phases of `cluster_query_genomes_then_match_to_references`.
fn cluster_from_precomputed_distances<C: ClusterDistanceFinder + std::marker::Sync>(
    genomes: &[&str],
    clusterer: &C,
    cluster_contigs: bool,
    contig_names: Option<&[&str]>,
    preclusterer_name: &str,
    preclusterer_cache: SortedPairGenomeDistanceCache,
) -> Vec<Vec<usize>> {
    let clusterer_name = clusterer.method_name();

    info!(
        "Preclustering with {} and clustering with {}",
        preclusterer_name, clusterer_name
    );

    let mut skip_clusterer = false;
    if clusterer_name == preclusterer_name {
        info!("Preclustering and clustering methods are the same, so reusing ANI values");
        skip_clusterer = true;
    }

    if skip_clusterer && !cluster_contigs {
        return greedy_cluster_from_cache(
            genomes.len(),
            &preclusterer_cache,
            clusterer.get_ani_threshold(),
        );
    }

    if cluster_contigs {
        info!("Clustering contigs using {} ..", preclusterer_name);
        skip_clusterer = true;
    }

    info!("Preclustering ..");
    let single_linkage_preclusters = if cluster_contigs {
        partition_sketches(contig_names.unwrap(), &preclusterer_cache)
    } else {
        partition_sketches(genomes, &preclusterer_cache)
    };
    trace!("Found preclusters: {:?}", single_linkage_preclusters);

    let all_clusters: Mutex<Vec<Vec<usize>>> = Mutex::new(vec![]);

    // Convert single linkage data structure into just a list of list of indices
    let mut preclusters: Vec<Vec<usize>> = single_linkage_preclusters
        .indices()
        .sets()
        .iter()
        .map(|cluster| {
            let mut indices: Vec<_> = cluster.to_vec();
            indices.sort_unstable();
            indices
        })
        .collect();

    // Sort preclusters so bigger clusters are started before smaller
    preclusters.sort_unstable_by_key(|c2| std::cmp::Reverse(c2.len()));
    debug!("After sorting, found preclusters {:?}", preclusters);
    info!(
        "Found {} preclusters. The largest contained {} genomes",
        preclusters.len(),
        preclusters[0].len()
    );

    info!("Finding representative genomes and assigning all genomes to these ..");
    preclusters
        .par_iter()
        .enumerate()
        .for_each(|(precluster_id, original_genome_indices)| {
            let precluster_preclusterer_cache =
                preclusterer_cache.transform_ids(original_genome_indices);
            let mut precluster_genomes = vec![];
            for original_genome_index in original_genome_indices {
                if !cluster_contigs {
                    precluster_genomes.push(genomes[*original_genome_index]);
                } else {
                    precluster_genomes.push(contig_names.unwrap()[*original_genome_index]);
                }
            }
            debug!(
                "Clustering pre-cluster {}, with genome indices {:?}",
                precluster_id, original_genome_indices
            );
            trace!(
                "Found precluster preclusterer cache {:#?}",
                precluster_preclusterer_cache
            );

            debug!(
                "Calculating genome representatives by {}+{} in precluster {} ..",
                preclusterer_name, clusterer_name, precluster_id
            );
            let (clusters, calculated_clusterer_anis) = find_precluster_cluster_representatives(
                clusterer,
                &precluster_preclusterer_cache,
                precluster_genomes.as_slice(),
                skip_clusterer,
            );
            debug!(
                "In precluster {}, found {} genome representatives",
                precluster_id,
                clusters.len()
            );

            debug!(
                "Assigning genomes to representatives by {}+{} in precluster {}..",
                preclusterer_name, clusterer_name, precluster_id
            );
            let clusters = find_precluster_cluster_memberships(
                clusterer,
                &clusters,
                &precluster_preclusterer_cache,
                precluster_genomes.as_slice(),
                calculated_clusterer_anis,
            );
            // Indices here are within this single linkage cluster only, so
            // here we map them back to their original indices, and then
            // insert back into the original array.
            for cluster in clusters {
                all_clusters.lock().unwrap().push(
                    cluster
                        .iter()
                        .map(|within_index| original_genome_indices[*within_index])
                        .collect(),
                );
            }
            debug!("Finished proccessing pre-cluster {}", precluster_id);
        });
    all_clusters.into_inner().unwrap()
}

/// Fast path when the precluster ANIs are also the cluster ANIs. Equivalent to the
/// per-precluster greedy + membership code below (preclusters are connected components of
/// the cache graph, so greedy in global index order gives the same reps), but O(pairs)
/// instead of O(n^2) per precluster with a global lock per (genome, rep) lookup.
/// Reps: in index order, a genome is a rep unless a previous rep has ANI >= threshold to it.
/// Members: each non-rep joins the rep with the highest cached ANI (ties: lowest rep index).
fn greedy_cluster_from_cache(
    num_genomes: usize,
    cache: &SortedPairGenomeDistanceCache,
    ani_threshold: f32,
) -> Vec<Vec<usize>> {
    info!(
        "Building neighbour lists from {} cached ANI values ..",
        cache.len()
    );
    let mut neighbours: Vec<Vec<(u32, f32)>> = vec![vec![]; num_genomes];
    for ((a, b), ani) in cache.iter() {
        if let Some(ani) = ani {
            neighbours[*a].push((*b as u32, *ani));
            neighbours[*b].push((*a as u32, *ani));
        }
    }
    info!("Finding representative genomes and assigning all genomes to these ..");
    // Index of each representative's cluster in `clusters`; None for non-representatives.
    let mut rep_cluster: Vec<Option<usize>> = vec![None; num_genomes];
    let mut clusters: Vec<Vec<usize>> = vec![];
    for (i, genome_neighbours) in neighbours.iter().enumerate() {
        let is_rep = !genome_neighbours.iter().any(|(j, ani)| {
            (*j as usize) < i && rep_cluster[*j as usize].is_some() && *ani >= ani_threshold
        });
        if is_rep {
            rep_cluster[i] = Some(clusters.len());
            clusters.push(vec![i]);
        }
    }
    for (i, genome_neighbours) in neighbours.iter().enumerate() {
        if rep_cluster[i].is_some() {
            continue;
        }
        // Highest ANI wins; ties go to the representative with the lowest index.
        let mut best: Option<(usize, f32)> = None;
        for (j, ani) in genome_neighbours.iter() {
            let j = *j as usize;
            if rep_cluster[j].is_none() {
                continue;
            }
            let better = match best {
                None => true,
                Some((best_j, best_ani)) => *ani > best_ani || (*ani == best_ani && j < best_j),
            };
            if better {
                best = Some((j, *ani));
            }
        }
        let (rep, _) = best.expect("non-representative genome without a representative");
        clusters[rep_cluster[rep].unwrap()].push(i);
    }
    info!("Found {} clusters", clusters.len());
    clusters
}

// /// Choose representatives, greedily assigning based on the min_ani threshold.
// fn find_minhash_representatives(
//     sketches: &[Sketch],
//     ani_threshold: f64)
//     -> BTreeSet<usize> {

//     let mut to_return: BTreeSet<usize> = BTreeSet::new();

//     for (i, sketch1) in sketches.iter().enumerate() {
//         let mut is_rep = true;
//         for j in &to_return {
//             let sketch2: &Sketch = &sketches[*j];
//             if distance(&sketch1.hashes, &sketch2.hashes, "", "", true)
//                 .expect("Failed to calculate distance by sketch comparison")
//                 .mashDistance
//                 <= ani_threshold {

//                 is_rep = false;
//                 break;
//             }
//         }
//         if is_rep {
//             to_return.insert(i);
//         }
//     }
//     return to_return;
// }

fn find_precluster_cluster_representatives<'a>(
    clusterer: &(impl ClusterDistanceFinder + std::marker::Sync),
    preclusterer_cache: &'a SortedPairGenomeDistanceCache,
    genomes: &[&str],
    skip_clusterer: bool,
) -> (BTreeSet<usize>, Cow<'a, SortedPairGenomeDistanceCache>) {
    let mut clusters_to_return: BTreeSet<usize> = BTreeSet::new();
    let mut clusterer_cache = SortedPairGenomeDistanceCache::new();

    for (i, _) in genomes.iter().enumerate() {
        // Gather a list of all genomes which pass the minhash threshold, sorted
        // so highest ANIs are first
        let mut minhash_indices_and_distances: Vec<_> = clusters_to_return
            .iter()
            .map(|j| (j, preclusterer_cache.get(&(i, *j))))
            .filter(|(_, ani_opt)| ani_opt.is_some())
            .map(|(j, ani_opt)| (j, ani_opt.unwrap()))
            .collect();
        minhash_indices_and_distances.sort_unstable_by(|a, b| a.1.partial_cmp(b.1).unwrap());
        let potential_refs: Vec<_> = minhash_indices_and_distances
            .into_iter()
            .map(|(rep_index, _)| *rep_index)
            .collect();

        // Clusterer all potential reps against the current genome
        let clusterer_anis = if skip_clusterer {
            compute_ani_from_preclusterer(
                preclusterer_cache,
                potential_refs.iter().collect::<Vec<_>>().as_slice(),
                &i,
            )
        } else {
            calculate_clusterer_many_to_one_pairwise_stop_early(
                clusterer,
                potential_refs
                    .iter()
                    .map(|ref_index| genomes[*ref_index])
                    .collect::<Vec<_>>()
                    .as_slice(),
                genomes[i],
            )
        };
        let mut is_rep = true;
        for (potential_ref, clusterer_ani) in potential_refs.into_iter().zip(clusterer_anis.iter())
        {
            debug!(
                "Read in clusterer {:?} from ref {} {} and genome {} {}",
                clusterer_ani, potential_ref, genomes[potential_ref], i, genomes[i]
            );
            // The reps always have a lower index that the genome under
            // consideration, and the cache key is in ascending order.
            if let Some(ani) = clusterer_ani {
                debug!(
                    "Inserting into cache {}/{} {:?}",
                    potential_ref, i, *clusterer_ani
                );
                if !skip_clusterer {
                    clusterer_cache.insert((potential_ref, i), *clusterer_ani);
                }
                if *ani >= clusterer.get_ani_threshold() {
                    is_rep = false
                }
            }
        }
        if is_rep {
            debug!("Genome designated representative: {} {}", i, genomes[i]);
            clusters_to_return.insert(i);
        }
    }

    // When skip_clusterer is true, return all ANI in preclusterer_cache. Borrow it rather than
    // cloning - skip_clusterer means the real clusterer is never invoked below, so
    // find_precluster_cluster_memberships never needs to mutate this cache and the clone would
    // be pure waste (this cache can be the full genome set, so cloning it is not free).
    // Fixes bug when transitive property is not satisfied (see test_contig_cluster_rep_bug_small)
    if skip_clusterer {
        (clusters_to_return, Cow::Borrowed(preclusterer_cache))
    } else {
        (clusters_to_return, Cow::Owned(clusterer_cache))
    }
}

/// Calculate Clusterer ANI values, submitting each genome pair in parallel.
fn calculate_clusterer_many_to_one_pairwise(
    clusterer: &(impl ClusterDistanceFinder + std::marker::Sync),
    query_genome_paths: &[&str],
    ref_genome_path: &str,
) -> Vec<Option<f32>> {
    query_genome_paths
        .par_iter()
        .map(|query_genome| clusterer.calculate_ani(query_genome, ref_genome_path))
        .collect()
}

/// Calculate Clusterer values, submitting each genome pair in parallel until one
/// passes the ani_threshold. Then stop. Return a list of Clusterer ANI values.
/// These need to be screened to determine if any passed the threshold.
fn calculate_clusterer_many_to_one_pairwise_stop_early(
    clusterer: &(impl ClusterDistanceFinder + std::marker::Sync),
    query_genome_paths: &[&str],
    ref_genome_path: &str,
) -> Vec<Option<f32>> {
    let to_return: Mutex<Vec<Option<f32>>> = Mutex::new(vec![None; query_genome_paths.len()]);

    query_genome_paths
        .par_iter()
        .enumerate()
        .find_any(|(i, query_genome)| {
            let ani = clusterer.calculate_ani(query_genome, ref_genome_path);
            to_return.lock().unwrap()[*i] = ani;
            match ani {
                Some(real_ani) => real_ani >= clusterer.get_ani_threshold(),
                None => false,
            }
        });

    to_return.into_inner().unwrap()
}

fn compute_ani_from_preclusterer(
    preclusterer_cache: &SortedPairGenomeDistanceCache,
    query_genome_indexes: &[&usize],
    ref_genome_index: &usize,
) -> Vec<Option<f32>> {
    query_genome_indexes
        .iter()
        .map(|query_genome| {
            let ani = preclusterer_cache.get(&(**query_genome, *ref_genome_index));
            ani.copied()
        })
        .collect::<Vec<_>>()
        .into_iter()
        .flatten()
        .collect()
}

// /// For each genome (sketch) assign it to the closest representative genome:
// fn find_minhash_memberships(
//     representatives: &BTreeSet<usize>,
//     sketches: &[Sketch],
// ) -> Vec<Vec<usize>> {

//     let mut rep_to_index = BTreeMap::new();
//     for (i, rep) in representatives.iter().enumerate() {
//         rep_to_index.insert(rep, i);
//     }

//     let mut to_return: Vec<Vec<usize>> = vec![vec![]; representatives.len()];
//     for (i, sketch1) in sketches.iter().enumerate() {
//         if representatives.contains(&i) {
//             to_return[rep_to_index[&i]].push(i);
//         } else {
//             let mut best_rep_min_ani = None;
//             let mut best_rep = None;
//             for rep in representatives.iter() {
//                 let dist = distance(&sketch1.hashes, &sketches[*rep].hashes, "", "", true)
//                     .expect("Failed to calculate distance by sketch comparison")
//                     .mashDistance;
//                 if best_rep_min_ani.is_none() || dist < best_rep_min_ani.unwrap() {
//                     best_rep = Some(rep);
//                     best_rep_min_ani = Some(dist);
//                 }
//             }
//             to_return[rep_to_index[best_rep.unwrap()]].push(i);
//         }
//     }
//     return to_return;
// }

/// Given a list of representative genomes and a list of genomes, assign each
/// genome to the closest representative.
fn find_precluster_cluster_memberships(
    clusterer: &(impl ClusterDistanceFinder + std::marker::Sync),
    representatives: &BTreeSet<usize>,
    preclusterer_cache: &SortedPairGenomeDistanceCache,
    genomes: &[&str],
    calculated_clusterer_anis: Cow<'_, SortedPairGenomeDistanceCache>,
) -> Vec<Vec<usize>> {
    let mut rep_to_index = BTreeMap::new();
    for (i, rep) in representatives.iter().enumerate() {
        rep_to_index.insert(rep, i);
    }

    debug!(
        "Before re-assignment, clusterer cache is {:#?}",
        calculated_clusterer_anis
    );

    let to_return: Mutex<Vec<Vec<usize>>> = Mutex::new(vec![vec![]; representatives.len()]);
    let calculated_clusterer_anis_lock = Mutex::new(calculated_clusterer_anis);

    // Push all reps first so they are at the beginning of the list.
    for i in representatives.iter() {
        to_return.lock().unwrap()[rep_to_index[&i]].push(*i)
    }

    genomes.par_iter().enumerate().for_each(|(i, _)| {
        if !representatives.contains(&i) {
            let potential_refs: Vec<&usize> = representatives
                .iter()
                .filter(|rep| {
                    if calculated_clusterer_anis_lock
                        .lock()
                        .unwrap()
                        .contains_key(&(i, **rep))
                    {
                        false // Clusterer not needed since already cached
                    } else {
                        preclusterer_cache.contains_key(&(i, **rep))
                    }
                })
                .collect();

            let new_clusterers = calculate_clusterer_many_to_one_pairwise(
                clusterer,
                &potential_refs
                    .iter()
                    .map(|ref_i| genomes[**ref_i])
                    .collect::<Vec<_>>(),
                genomes[i],
            );
            for (ref_i, ani_opt) in potential_refs.iter().zip(new_clusterers.iter()) {
                calculated_clusterer_anis_lock
                    .lock()
                    .unwrap()
                    .to_mut()
                    .insert((i, **ref_i), *ani_opt);
            }

            // TODO: Is there Clusterer bugs here? Donovan/Pierre seem to think so
            let mut best_rep_min_ani = None;
            let mut best_rep = None;
            for rep in representatives.iter() {
                let clusterer: Option<f32> = match i < *rep {
                    true => match calculated_clusterer_anis_lock
                        .lock()
                        .unwrap()
                        .get(&(i, *rep))
                    {
                        // ani could be known as f32, None for calculated
                        // but below threshold, of not calculated. If not calculated, it isn't nearby
                        Some(ani_opt) => ani_opt.as_ref().copied(),
                        None => None,
                    },
                    false => match calculated_clusterer_anis_lock
                        .lock()
                        .unwrap()
                        .get(&(*rep, i))
                    {
                        Some(ani_opt) => ani_opt.as_ref().copied(),
                        None => None,
                    },
                };
                debug!(
                    "Between rep {} {} and genome {} {}, after decaching found clusterer {:?}",
                    rep, genomes[*rep], i, genomes[i], clusterer
                );

                if clusterer.is_some()
                    && (best_rep_min_ani.is_none()
                        || clusterer.unwrap() > best_rep_min_ani.unwrap())
                {
                    best_rep = Some(rep);
                    best_rep_min_ani = clusterer;
                }
            }
            to_return.lock().unwrap()[rep_to_index[best_rep.unwrap()]].push(i);
        }
    });

    to_return.into_inner().unwrap()
}

/// Create sub-sets by single linkage clustering
fn partition_sketches(
    genomes: &[&str],
    preclusterer_cache: &SortedPairGenomeDistanceCache,
) -> DisjointSetVec<usize> {
    let mut to_return: DisjointSetVec<usize> = DisjointSetVec::with_capacity(genomes.len());
    for (i, _) in genomes.iter().enumerate() {
        to_return.push(i);
    }

    // Join only the pairs actually stored, rather than testing all n^2/2 index pairs.
    for &(i, j) in preclusterer_cache.keys() {
        debug!(
            "During preclustering, found a match between genomes {} and {}",
            i, j
        );
        to_return.join(i, j);
    }

    to_return
}

#[cfg(test)]
mod tests {
    use super::*;

    fn init() {
        let _ = env_logger::builder().is_test(true).try_init();
    }

    // #[test]
    // fn test_minhash_hello_world() {
    //     init();
    //     let clusters = minhash_clusters(
    //         &["tests/data/abisko4/73.20120800_S1X.13.fna",
    //           "tests/data/abisko4/73.20120600_S2D.19.fna",
    //           "tests/data/abisko4/73.20120700_S3X.12.fna",
    //           "tests/data/abisko4/73.20110800_S2D.13.fna",
    //         ],
    //         95.0,
    //         1000,
    //         21,
    //         None,
    //     );
    //     assert_eq!(
    //         vec![vec![0,1,2,3]],
    //         clusters
    //     )
    // }

    // #[test]
    // fn test_minhash_two_clusters() {
    //     init();
    //     let clusters = minhash_clusters(
    //         &["tests/data/abisko4/73.20120800_S1X.13.fna",
    //           "tests/data/abisko4/73.20120600_S2D.19.fna",
    //           "tests/data/abisko4/73.20120700_S3X.12.fna",
    //           "tests/data/abisko4/73.20110800_S2D.13.fna",
    //         ],
    //         98.0,
    //         1000,
    //         21,
    //         None,
    //     );
    //     assert_eq!(
    //         vec![vec![0,1,3],vec![2]],
    //         clusters
    //     )
    // }

    #[test]
    fn test_minhash_fastani_hello_world() {
        init();
        let mut clusters = cluster(
            &[
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "tests/data/abisko4/73.20120700_S3X.12.fna",
                "tests/data/abisko4/73.20110800_S2D.13.fna",
            ],
            &crate::finch::FinchPreclusterer {
                min_ani: 0.9,
                num_kmers: 1000,
                kmer_length: 21,
                low_memory: false,
            },
            &crate::fastani::FastaniClusterer {
                threshold: 95.0,
                min_aligned_threshold: 0.2,
                fraglen: 3000,
            },
            false,
            None,
            None,
            true,
        );
        for cluster in clusters.iter_mut() {
            cluster.sort_unstable();
        }
        assert_eq!(vec![vec![0, 1, 2, 3]], clusters)
    }

    #[test]
    fn test_minhash_fastani_two_clusters_same_ani() {
        init();
        let mut clusters = cluster(
            &[
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "tests/data/abisko4/73.20120700_S3X.12.fna",
                "tests/data/abisko4/73.20110800_S2D.13.fna",
            ],
            &crate::finch::FinchPreclusterer {
                min_ani: 0.9,
                num_kmers: 1000,
                kmer_length: 21,
                low_memory: false,
            },
            &crate::fastani::FastaniClusterer {
                threshold: 98.0,
                min_aligned_threshold: 0.2,
                fraglen: 3000,
            },
            false,
            None,
            None,
            true,
        );
        for cluster in clusters.iter_mut() {
            cluster.sort_unstable();
        }
        assert_eq!(vec![vec![0, 1, 3], vec![2]], clusters)
    }

    #[test]
    fn test_minhash_fastani_two_clusters_low_minhash_ani() {
        init();
        let mut clusters = cluster(
            &[
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "tests/data/abisko4/73.20120700_S3X.12.fna",
                "tests/data/abisko4/73.20110800_S2D.13.fna",
            ],
            &crate::finch::FinchPreclusterer {
                min_ani: 0.9,
                num_kmers: 1000,
                kmer_length: 21,
                low_memory: false,
            },
            &crate::fastani::FastaniClusterer {
                threshold: 98.0,
                min_aligned_threshold: 0.2,
                fraglen: 3000,
            },
            false,
            None,
            None,
            true,
        );
        for cluster in clusters.iter_mut() {
            cluster.sort_unstable();
        }
        assert_eq!(vec![vec![0, 1, 3], vec![2]], clusters)
    }

    #[test]
    fn test_minhash_skani_hello_world() {
        init();
        let mut clusters = cluster(
            &[
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "tests/data/abisko4/73.20120700_S3X.12.fna",
                "tests/data/abisko4/73.20110800_S2D.13.fna",
            ],
            &crate::finch::FinchPreclusterer {
                min_ani: 0.9,
                num_kmers: 1000,
                kmer_length: 21,
                low_memory: false,
            },
            &crate::skani::SkaniClusterer {
                threshold: 95.0,
                min_aligned_threshold: 0.2,
                both_min_af: false,
                small_genomes: false,
                skip_sanitize_headers: false,
            },
            false,
            None,
            None,
            true,
        );
        for cluster in clusters.iter_mut() {
            cluster.sort_unstable();
        }
        assert_eq!(vec![vec![0, 1, 2, 3]], clusters)
    }

    #[test]
    fn test_minhash_skani_two_clusters_same_ani() {
        init();
        let mut clusters = cluster(
            &[
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "tests/data/abisko4/73.20120700_S3X.12.fna",
                "tests/data/abisko4/73.20110800_S2D.13.fna",
            ],
            &crate::finch::FinchPreclusterer {
                min_ani: 0.9,
                num_kmers: 1000,
                kmer_length: 21,
                low_memory: false,
            },
            &crate::skani::SkaniClusterer {
                threshold: 99.0,
                min_aligned_threshold: 0.2,
                both_min_af: false,
                small_genomes: false,
                skip_sanitize_headers: false,
            },
            false,
            None,
            None,
            true,
        );
        for cluster in clusters.iter_mut() {
            cluster.sort_unstable();
        }
        assert_eq!(vec![vec![0, 1, 3], vec![2]], clusters)
    }

    #[test]
    fn test_skani_skani_two_clusters_same_ani() {
        init();
        let mut clusters = cluster(
            &[
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "tests/data/abisko4/73.20120700_S3X.12.fna",
                "tests/data/abisko4/73.20110800_S2D.13.fna",
            ],
            &crate::skani::SkaniPreclusterer {
                threshold: 90.0,
                min_aligned_threshold: 0.2,
                both_min_af: false,
                small_genomes: false,
                threads: 1,
                low_memory: false,
                skip_sanitize_headers: false,
            },
            &crate::skani::SkaniClusterer {
                threshold: 99.0,
                min_aligned_threshold: 0.2,
                both_min_af: false,
                small_genomes: false,
                skip_sanitize_headers: false,
            },
            false,
            None,
            None,
            true,
        );
        for cluster in clusters.iter_mut() {
            cluster.sort_unstable();
        }
        assert_eq!(vec![vec![0, 1, 3], vec![2]], clusters)
    }

    #[test]
    fn test_skani_skani_two_preclusters() {
        init();
        let mut clusters = cluster(
            &[
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "tests/data/abisko4/73.20120700_S3X.12.fna",
                "tests/data/abisko4/73.20110800_S2D.13.fna",
                "tests/data/antonio_mags/BE_RX_R2_MAG52.fna",
            ],
            &crate::skani::SkaniPreclusterer {
                threshold: 90.0,
                min_aligned_threshold: 0.2,
                both_min_af: false,
                small_genomes: false,
                threads: 1,
                low_memory: false,
                skip_sanitize_headers: false,
            },
            &crate::skani::SkaniClusterer {
                threshold: 99.0,
                min_aligned_threshold: 0.2,
                both_min_af: false,
                small_genomes: false,
                skip_sanitize_headers: false,
            },
            false,
            None,
            None,
            true,
        );
        for cluster in clusters.iter_mut() {
            cluster.sort_unstable();
        }
        clusters.sort_unstable();
        assert_eq!(vec![vec![0, 1, 3], vec![2], vec![4]], clusters)
    }

    #[test]
    fn test_skani_skani_low_memory() {
        init();
        let mut clusters = cluster(
            &[
                "tests/data/abisko4/73.20120800_S1X.13.fna",
                "tests/data/abisko4/73.20120600_S2D.19.fna",
                "tests/data/abisko4/73.20120700_S3X.12.fna",
                "tests/data/abisko4/73.20110800_S2D.13.fna",
                "tests/data/antonio_mags/BE_RX_R2_MAG52.fna",
            ],
            &crate::skani::SkaniPreclusterer {
                threshold: 90.0,
                min_aligned_threshold: 0.2,
                both_min_af: false,
                small_genomes: false,
                threads: 1,
                low_memory: true,
                skip_sanitize_headers: false,
            },
            &crate::skani::SkaniClusterer {
                threshold: 99.0,
                min_aligned_threshold: 0.2,
                both_min_af: false,
                small_genomes: false,
                skip_sanitize_headers: false,
            },
            false,
            None,
            None,
            true,
        );
        for cluster in clusters.iter_mut() {
            cluster.sort_unstable();
        }
        clusters.sort_unstable();
        assert_eq!(vec![vec![0, 1, 3], vec![2], vec![4]], clusters)
    }

    #[test]
    fn test_contig_cluster() {
        init();
        let mut clusters = cluster(
            &["tests/data/contigs/contigs.fna"],
            &crate::skani::SkaniPreclusterer {
                threshold: 90.0,
                min_aligned_threshold: 0.2,
                both_min_af: false,
                small_genomes: false,
                threads: 1,
                low_memory: false,
                skip_sanitize_headers: false,
            },
            &crate::skani::SkaniClusterer {
                threshold: 99.0,
                min_aligned_threshold: 0.2,
                both_min_af: false,
                small_genomes: false,
                skip_sanitize_headers: false,
            },
            true,
            Some(&[
                "73.20110600_S2D.10_contig_13024",
                "73.20110600_S2D.10_contig_13024_2",
                "73.20110600_S2D.10_contig_50844",
                "73.20110600_S2D.10_contig_37820",
            ]),
            None,
            true,
        );
        for cluster in clusters.iter_mut() {
            cluster.sort_unstable();
        }
        clusters.sort_unstable();
        assert_eq!(vec![vec![0, 1], vec![2], vec![3]], clusters)
    }

    #[test]
    fn test_greedy_cluster_from_cache() {
        init();
        // 0-1 97, 1-2 96 (0-2 not similar), 2-3 99, 3-4 95.5 (2-4 not similar),
        // 5 ties between reps 0 and 2, 6 is closer to rep 2 than rep 0.
        let mut cache = SortedPairGenomeDistanceCache::new();
        cache.insert((0, 1), Some(97.0));
        cache.insert((1, 2), Some(96.0));
        cache.insert((2, 3), Some(99.0));
        cache.insert((3, 4), Some(95.5));
        cache.insert((0, 5), Some(96.0));
        cache.insert((5, 2), Some(96.0));
        cache.insert((0, 6), Some(96.0));
        cache.insert((2, 6), Some(98.0));
        let mut clusters = greedy_cluster_from_cache(8, &cache, 95.0);
        clusters.sort();
        assert_eq!(
            vec![vec![0, 1, 5], vec![2, 3, 6], vec![4], vec![7]],
            clusters
        );
    }

    #[test]
    fn test_greedy_cluster_from_cache_threshold_above_precluster() {
        init();
        // Cached ANI below the clustering threshold: 1 is its own rep, but 2 (similar to both
        // reps 0 and 1 above the threshold) joins the higher-ANI rep.
        let mut cache = SortedPairGenomeDistanceCache::new();
        cache.insert((0, 1), Some(96.0));
        cache.insert((0, 2), Some(97.5));
        cache.insert((1, 2), Some(98.0));
        let mut clusters = greedy_cluster_from_cache(3, &cache, 97.0);
        clusters.sort();
        assert_eq!(vec![vec![0], vec![1, 2]], clusters);
    }

    #[test]
    fn test_partition_sketches_single_linkage() {
        init();
        let genomes = ["g0", "g1", "g2", "g3", "g4", "g5"];
        let mut cache = SortedPairGenomeDistanceCache::new();
        // Chain 0-2-3 transitively, 4-5 directly (inserted in reverse order), 1 alone
        cache.insert((0, 2), Some(96.0));
        cache.insert((3, 2), Some(97.0));
        cache.insert((5, 4), Some(98.0));

        let mut sets: Vec<Vec<usize>> = partition_sketches(&genomes, &cache)
            .indices()
            .sets()
            .iter()
            .map(|s| {
                let mut v = s.to_vec();
                v.sort_unstable();
                v
            })
            .collect();
        sets.sort_unstable();
        assert_eq!(vec![vec![0, 2, 3], vec![1], vec![4, 5]], sets);
    }
}
