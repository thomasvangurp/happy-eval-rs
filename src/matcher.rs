/*
 * Pure-Rust haplotype-equivalence matcher.
 *
 * The path-selection behavior is based on RTG vcfeval, whose source is
 * distributed under the BSD 2-Clause license. See LICENSE-RTG.txt.
 */

use std::cmp::{max, min};
use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::rc::Rc;

use anyhow::{Context, Result};
use rayon::prelude::*;

use crate::bed::BedRegions;
use crate::fasta::ReferenceFasta;
use crate::vcf::Variant;

/// Minimum variant-free reference gap (bp) used to split a large contig into
/// independent chunks for intra-contig Rayon parallelism.
const SAFE_CHUNK_GAP: usize = 2_000;
/// Only split contigs with at least this many total variants.
const MIN_VARIANTS_FOR_CHUNKING: usize = 500;

/// GA4GH benchmarking decision (`FORMAT/BD`).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Decision {
    Tp,
    Fn,
    Fp,
    Unk,
}

impl Decision {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Tp => "TP",
            Self::Fn => "FN",
            Self::Fp => "FP",
            Self::Unk => "UNK",
        }
    }
}

/// GA4GH match/mismatch kind (`FORMAT/BK`).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum MatchKind {
    /// Genotype match (`TP`).
    GenotypeMatch,
    /// Allele match with genotype mismatch (`FP.gt`).
    AlleleMatch,
    /// Local / overlapping allele mismatch (`FP.al`).
    LocalMatch,
    /// No match.
    None,
}

impl MatchKind {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::GenotypeMatch => "gm",
            Self::AlleleMatch => "am",
            Self::LocalMatch => "lm",
            Self::None => ".",
        }
    }
}

/// Per-record benchmarking classification.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct CallOutcome {
    pub decision: Decision,
    pub kind: MatchKind,
    pub in_conf: bool,
}

/// Complete matching result for one filter mode (`ALL` or `PASS`).
#[derive(Clone, Debug)]
pub struct EvalPassResult {
    pub filter_name: &'static str,
    pub truth_outcomes: Vec<CallOutcome>,
    /// Indices into the original decomposed query slice (for `PASS`, only PASS records).
    pub query_indices: Vec<usize>,
    pub query_outcomes: Vec<CallOutcome>,
}

/// Full evaluation output across truth, query, and filter modes.
#[derive(Debug)]
pub struct BenchmarkResult {
    pub truth: Vec<Variant>,
    pub query: Vec<Variant>,
    pub evaluated_contigs: HashSet<String>,
    pub passes: Vec<EvalPassResult>,
}

#[derive(Clone, Copy, Debug)]
enum Side {
    Truth,
    Query,
}

#[derive(Clone, Debug)]
struct TaggedVariant {
    side: Side,
    index: usize,
    chrom: String,
    start: usize,
    end: usize,
}

#[derive(Clone, Debug)]
struct SideState {
    selected: Vec<bool>,
    included: usize,
}

type HaplotypePair = (Vec<u8>, Vec<u8>);

#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct AlleleEdit {
    start: usize,
    end: usize,
    alternate: Vec<u8>,
}

#[derive(Clone, Debug)]
struct PreparedVariant {
    start: usize,
    end: usize,
    edits: Vec<Option<Rc<AlleleEdit>>>,
}

#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct PlaybackKey {
    template_position: isize,
    position_in_allele: Option<usize>,
    next_allele: Option<Rc<AlleleEdit>>,
    queued_alleles: Vec<Rc<AlleleEdit>>,
    finished: bool,
}

#[derive(Clone, Debug)]
struct Playback {
    template_position: isize,
    position_in_allele: Option<usize>,
    next_allele: Option<Rc<AlleleEdit>>,
    queued_alleles: VecDeque<Rc<AlleleEdit>>,
    last_allele_end: isize,
    finished: bool,
}

impl Playback {
    fn new() -> Self {
        Self {
            template_position: -1,
            position_in_allele: None,
            next_allele: None,
            queued_alleles: VecDeque::new(),
            last_allele_end: -1,
            finished: false,
        }
    }

    fn key(&self) -> PlaybackKey {
        PlaybackKey {
            template_position: self.template_position,
            position_in_allele: self.position_in_allele,
            next_allele: self.next_allele.clone(),
            queued_alleles: self.queued_alleles.iter().cloned().collect(),
            finished: self.finished,
        }
    }

    fn add(&mut self, edit: Option<&Rc<AlleleEdit>>) {
        let Some(edit) = edit else {
            return;
        };
        if edit.start == edit.end && edit.alternate.is_empty() {
            return;
        }
        self.last_allele_end = edit.end as isize;
        if self.next_allele.is_none() {
            self.next_allele = Some(Rc::clone(edit));
        } else {
            self.queued_alleles.push_back(Rc::clone(edit));
        }
    }

    fn is_new(&self, edit: Option<&Rc<AlleleEdit>>) -> bool {
        edit.is_none_or(|edit| edit.start as isize >= self.last_allele_end)
    }

    fn is_on_template(&self) -> bool {
        self.position_in_allele.is_none()
    }

    fn wants_future_variant_bases(&self) -> bool {
        let Some(next) = &self.next_allele else {
            return true;
        };
        if let Some(position) = self.position_in_allele
            && position < next.alternate.len().saturating_sub(1)
        {
            return false;
        }
        self.queued_alleles
            .iter()
            .all(|allele| allele.alternate.is_empty())
    }

    fn has_next(&self, template_len: usize) -> bool {
        self.template_position < template_len as isize - 1
    }

    fn step(&mut self, template_len: usize) {
        if !self.has_next(template_len) {
            self.finished = true;
            return;
        }
        if self.is_on_template() {
            self.template_position += 1;
            if self
                .next_allele
                .as_ref()
                .is_some_and(|allele| allele.start as isize == self.template_position)
            {
                self.position_in_allele = Some(0);
            }
        } else {
            self.position_in_allele = self.position_in_allele.map(|position| position + 1);
        }

        while let Some(current) = self.next_allele.as_ref() {
            if self.position_in_allele != Some(current.alternate.len()) {
                break;
            }
            self.template_position = current.end as isize;
            self.position_in_allele = None;
            self.next_allele = self.queued_alleles.pop_front();
            let Some(next) = self.next_allele.as_ref() else {
                break;
            };
            if self.template_position < next.start as isize {
                break;
            }
            self.position_in_allele = Some(0);
            if self.template_position != next.start as isize {
                // RTG rejects this orientation as an out-of-order playback.
                self.finished = true;
                break;
            }
        }
    }

    fn move_forward(&mut self, position: usize, template_len: usize) {
        debug_assert!(self.is_on_template());
        self.template_position = position as isize - 1;
        self.step(template_len);
    }

    fn nucleotide(&self, reference: &[u8]) -> u8 {
        if let (Some(position), Some(allele)) = (self.position_in_allele, self.next_allele.as_ref())
        {
            return allele.alternate.get(position).copied().unwrap_or(b'N');
        }
        reference
            .get(self.template_position.max(0) as usize)
            .copied()
            .unwrap_or(b'N')
    }
}

#[derive(Clone, Debug)]
struct IncludedVariant {
    index: usize,
    orientation: [usize; 2],
}

#[derive(Clone, Debug)]
struct HistoryNode<T> {
    value: T,
    previous: Option<Rc<HistoryNode<T>>>,
}

#[derive(Clone, Debug)]
struct History<T> {
    head: Option<Rc<HistoryNode<T>>>,
    len: usize,
}

impl<T> History<T> {
    fn new() -> Self {
        Self { head: None, len: 0 }
    }

    fn push(&mut self, value: T) {
        self.head = Some(Rc::new(HistoryNode {
            value,
            previous: self.head.clone(),
        }));
        self.len += 1;
    }

    fn last(&self) -> Option<&T> {
        self.head.as_ref().map(|node| &node.value)
    }

    fn for_each_reverse(&self, mut action: impl FnMut(&T)) {
        let mut node = self.head.as_deref();
        while let Some(current) = node {
            action(&current.value);
            node = current.previous.as_deref();
        }
    }
}

#[derive(Clone, Debug)]
struct StreamHalfPath {
    haplotypes: [Playback; 2],
    included: History<IncludedVariant>,
    variant_index: isize,
    variant_end_position: usize,
    included_variant_end_position: usize,
}

impl StreamHalfPath {
    fn new() -> Self {
        Self {
            haplotypes: [Playback::new(), Playback::new()],
            included: History::new(),
            variant_index: -1,
            variant_end_position: 0,
            included_variant_end_position: 0,
        }
    }

    fn key(&self) -> [PlaybackKey; 2] {
        [self.haplotypes[0].key(), self.haplotypes[1].key()]
    }

    fn position(&self) -> isize {
        max(
            self.haplotypes[0].template_position,
            self.haplotypes[1].template_position,
        )
    }

    fn trailing_haplotype(&self) -> Option<usize> {
        let first = self.haplotypes[0].template_position;
        let second = self.haplotypes[1].template_position;
        match first.cmp(&second) {
            std::cmp::Ordering::Less => Some(0),
            std::cmp::Ordering::Greater => Some(1),
            std::cmp::Ordering::Equal => None,
        }
    }

    fn wants_future_variant_bases(&self) -> bool {
        self.haplotypes
            .iter()
            .any(Playback::wants_future_variant_bases)
    }

    fn is_on_template(&self) -> bool {
        self.haplotypes.iter().all(Playback::is_on_template)
    }

    fn is_new(&self, variant: &PreparedVariant, orientation: [usize; 2]) -> bool {
        if variant.start >= self.included_variant_end_position {
            return true;
        }
        self.haplotypes.iter().enumerate().all(|(haplotype, path)| {
            path.is_new(
                orientation[haplotype]
                    .checked_sub(1)
                    .and_then(|index| variant.edits.get(index))
                    .and_then(Option::as_ref),
            )
        })
    }

    fn include(&mut self, index: usize, variant: &PreparedVariant, orientation: [usize; 2]) {
        self.variant_index = index as isize;
        self.variant_end_position = max(self.variant_end_position, variant.end);
        self.included_variant_end_position = max(self.included_variant_end_position, variant.end);
        for (haplotype, path) in self.haplotypes.iter_mut().enumerate() {
            let edit = orientation[haplotype]
                .checked_sub(1)
                .and_then(|edit_index| variant.edits.get(edit_index))
                .and_then(Option::as_ref);
            path.add(edit);
        }
        self.included.push(IncludedVariant { index, orientation });
    }

    fn exclude(&mut self, index: usize, variant: &PreparedVariant) {
        self.variant_index = index as isize;
        self.variant_end_position = max(self.variant_end_position, variant.end);
    }

    fn move_forward(&mut self, position: usize, template_len: usize) {
        for haplotype in &mut self.haplotypes {
            haplotype.move_forward(position, template_len);
        }
    }
}

#[derive(Clone, Debug)]
struct StreamPath {
    query: StreamHalfPath,
    truth: StreamHalfPath,
    sync_points: History<isize>,
    query_since_sync: usize,
    truth_since_sync: usize,
}

impl StreamPath {
    fn new() -> Self {
        Self {
            query: StreamHalfPath::new(),
            truth: StreamHalfPath::new(),
            sync_points: History::new(),
            query_since_sync: 0,
            truth_since_sync: 0,
        }
    }

    fn key(&self) -> ([PlaybackKey; 2], [PlaybackKey; 2]) {
        (self.query.key(), self.truth.key())
    }

    fn finished(&self) -> bool {
        self.query.haplotypes.iter().all(|path| path.finished)
            && self.truth.haplotypes.iter().all(|path| path.finished)
    }

    fn in_sync(&self) -> bool {
        self.query.trailing_haplotype().is_none()
            && self.truth.trailing_haplotype().is_none()
            && self.query.position() == self.truth.position()
            && self.query.position() >= self.query.included_variant_end_position as isize
            && self.truth.position() >= self.truth.included_variant_end_position as isize
            && self.query.is_on_template()
            && self.truth.is_on_template()
    }

    fn matches(&self, reference: &[u8]) -> bool {
        (0..2).all(|haplotype| {
            self.query.haplotypes[haplotype].finished
                || self.truth.haplotypes[haplotype].finished
                || self.query.haplotypes[haplotype].nucleotide(reference)
                    == self.truth.haplotypes[haplotype].nucleotide(reference)
        })
    }

    fn has_no_op(&self) -> bool {
        (self.truth_since_sync == 0 && self.query_since_sync > 0)
            || (self.query_since_sync == 0 && self.truth_since_sync > 0)
    }

    fn prepare_sync(&mut self) {
        if !self.in_sync() {
            return;
        }
        let position = self.query.position();
        if self.sync_points.last().copied() != Some(position) {
            self.sync_points.push(position);
        }
        self.query_since_sync = 0;
        self.truth_since_sync = 0;
    }

    fn step(&mut self, template_len: usize) {
        if let Some(trailing) = self.query.trailing_haplotype() {
            self.query.haplotypes[trailing].step(template_len);
            self.truth.haplotypes[trailing].step(template_len);
        } else {
            for haplotype in 0..2 {
                self.query.haplotypes[haplotype].step(template_len);
                self.truth.haplotypes[haplotype].step(template_len);
            }
        }
    }
}

/// Decompose compound-heterozygous multiallelic query records whose alleles sit
/// at distinct primitive loci, matching `hap.py`'s `VariantPrimitiveSplitter`.
pub fn decompose_query_variants(variants: Vec<Variant>) -> Vec<Variant> {
    let mut output = Vec::with_capacity(variants.len());
    for mut variant in variants {
        variant.gt = variant.gt.map(|allele| {
            if allele > 0
                && variant
                    .alternates
                    .get(allele - 1)
                    .is_some_and(|alternate| alternate == b"*")
            {
                0
            } else {
                allele
            }
        });
        let mut selected = variant
            .gt
            .iter()
            .copied()
            .filter(|allele| {
                *allele > 0
                    && variant
                        .alternates
                        .get(*allele - 1)
                        .is_some_and(|alternate| alternate != b"*")
            })
            .collect::<Vec<_>>();
        selected.sort_unstable();
        selected.dedup();
        if selected.len() < 2 {
            output.push(variant);
            continue;
        }

        let loci = selected
            .iter()
            .filter_map(|allele| {
                trimmed_allele(&variant, *allele).map(|(start, end, _)| (start, end))
            })
            .collect::<Vec<_>>();
        let same_locus = loci
            .first()
            .is_some_and(|first| loci.iter().all(|locus| locus == first));
        if loci.len() != selected.len() || same_locus {
            output.push(variant);
            continue;
        }

        for allele in selected {
            let (edit_start, edit_end, edit_alternate) =
                trimmed_allele(&variant, allele).expect("selected allele exists");
            let reference_start = edit_start - variant.start;
            let reference_end = edit_end - variant.start;
            output.push(Variant {
                id: 0,
                chrom: variant.chrom.clone(),
                start: edit_start,
                end: edit_end,
                reference: variant.reference[reference_start..reference_end].to_vec(),
                alternates: vec![edit_alternate.to_vec()],
                gt: [0, 1],
                phased: false,
                is_pass: variant.is_pass,
                filter: variant.filter.clone(),
                qual: variant.qual,
            });
        }
    }
    output.sort_by(|a, b| {
        a.chrom
            .cmp(&b.chrom)
            .then_with(|| a.start.cmp(&b.start))
            .then_with(|| a.end.cmp(&b.end))
    });
    for (id, variant) in output.iter_mut().enumerate() {
        variant.id = id;
    }
    output
}

fn make_clusters(truth: &[Variant], query: &[Variant], gap: usize) -> Vec<Vec<TaggedVariant>> {
    let mut tagged = Vec::with_capacity(truth.len() + query.len());
    tagged.extend(
        truth
            .iter()
            .enumerate()
            .map(|(index, variant)| TaggedVariant {
                side: Side::Truth,
                index,
                chrom: variant.chrom.clone(),
                start: variant.start,
                end: variant.end,
            }),
    );
    tagged.extend(
        query
            .iter()
            .enumerate()
            .map(|(index, variant)| TaggedVariant {
                side: Side::Query,
                index,
                chrom: variant.chrom.clone(),
                start: variant.start,
                end: variant.end,
            }),
    );
    tagged.sort_by(|left, right| {
        (&left.chrom, left.start, left.end).cmp(&(&right.chrom, right.start, right.end))
    });

    let mut clusters = Vec::new();
    let mut current = Vec::new();
    let mut current_end = 0usize;
    for variant in tagged {
        let starts_new_contig = current
            .first()
            .is_some_and(|first: &TaggedVariant| first.chrom != variant.chrom);
        if !current.is_empty()
            && (starts_new_contig || variant.start > current_end.saturating_add(gap))
        {
            clusters.push(std::mem::take(&mut current));
            current_end = 0;
        }
        current_end = max(current_end, variant.end);
        current.push(variant);
    }
    if !current.is_empty() {
        clusters.push(current);
    }
    clusters
}

fn orientations(variant: &Variant, squash_ploidy: bool) -> Vec<[usize; 2]> {
    if squash_ploidy {
        let mut unique = Vec::with_capacity(2);
        for &a in &variant.gt {
            if a > 0
                && variant
                    .alternates
                    .get(a - 1)
                    .is_some_and(|alt| alt != b"*")
                && !unique.contains(&a)
            {
                unique.push(a);
            }
        }
        return unique.into_iter().map(|a| [a, a]).collect();
    }
    if variant.phased || variant.gt[0] == variant.gt[1] {
        vec![variant.gt]
    } else {
        vec![variant.gt, [variant.gt[1], variant.gt[0]]]
    }
}

fn trimmed_allele(variant: &Variant, allele_index: usize) -> Option<(usize, usize, &[u8])> {
    let alternate = variant.alternates.get(allele_index.checked_sub(1)?)?;
    if alternate == b"*" {
        return Some((variant.start, variant.start, &[]));
    }
    let mut leading = 0usize;
    while leading < variant.reference.len()
        && leading < alternate.len()
        && variant.reference[leading] == alternate[leading]
    {
        leading += 1;
    }
    let mut trailing = 0usize;
    while trailing < variant.reference.len().saturating_sub(leading)
        && trailing < alternate.len().saturating_sub(leading)
        && variant.reference[variant.reference.len() - 1 - trailing]
            == alternate[alternate.len() - 1 - trailing]
    {
        trailing += 1;
    }
    Some((
        variant.start + leading,
        variant.end - trailing,
        &alternate[leading..alternate.len() - trailing],
    ))
}

fn render_haplotype(
    reference: &[u8],
    segment_start: usize,
    segment_end: usize,
    variants: &[&Variant],
    choices: &[Option<[usize; 2]>],
    haplotype: usize,
) -> Option<Vec<u8>> {
    let mut output = Vec::with_capacity(segment_end - segment_start + 32);
    let mut cursor = segment_start;
    for (variant, choice) in variants.iter().zip(choices) {
        let Some(orientation) = choice else {
            continue;
        };
        let allele_index = orientation[haplotype];
        if allele_index == 0 {
            continue;
        }
        if variant.alternates.get(allele_index - 1)? == b"*" {
            continue;
        }
        if variant.end > reference.len()
            || reference.get(variant.start..variant.end)? != variant.reference
        {
            return None;
        }
        let (allele_start, allele_end, alternate) = trimmed_allele(variant, allele_index)?;
        if allele_start < cursor {
            return None;
        }
        output.extend_from_slice(reference.get(cursor..allele_start)?);
        output.extend_from_slice(alternate);
        cursor = allele_end;
    }
    output.extend_from_slice(reference.get(cursor..segment_end)?);
    Some(output)
}

fn enumerate_states(
    variants: &[&Variant],
    reference: &[u8],
    segment_start: usize,
    segment_end: usize,
    max_states: usize,
    squash_ploidy: bool,
) -> HashMap<HaplotypePair, SideState> {
    struct Enumerator<'a> {
        variants: &'a [&'a Variant],
        reference: &'a [u8],
        segment_start: usize,
        segment_end: usize,
        max_states: usize,
        squash_ploidy: bool,
        choices: Vec<Option<[usize; 2]>>,
        states: HashMap<HaplotypePair, SideState>,
        visited: usize,
    }

    impl Enumerator<'_> {
        fn visit(&mut self, index: usize) {
            if self.visited >= self.max_states {
                return;
            }
            if index < self.variants.len() {
                self.choices.push(None);
                self.visit(index + 1);
                self.choices.pop();
                for orientation in orientations(self.variants[index], self.squash_ploidy) {
                    self.choices.push(Some(orientation));
                    self.visit(index + 1);
                    self.choices.pop();
                    if self.visited >= self.max_states {
                        break;
                    }
                }
                return;
            }

            self.visited += 1;
            let Some(mut first) = render_haplotype(
                self.reference,
                self.segment_start,
                self.segment_end,
                self.variants,
                &self.choices,
                0,
            ) else {
                return;
            };
            let Some(mut second) = render_haplotype(
                self.reference,
                self.segment_start,
                self.segment_end,
                self.variants,
                &self.choices,
                1,
            ) else {
                return;
            };
            if second < first {
                std::mem::swap(&mut first, &mut second);
            }
            let selected: Vec<bool> = self.choices.iter().map(Option::is_some).collect();
            let included = selected.iter().filter(|value| **value).count();
            let state = SideState { selected, included };
            self.states
                .entry((first, second))
                .and_modify(|old| {
                    if state.included > old.included
                        || (state.included == old.included && state.selected < old.selected)
                    {
                        *old = state.clone();
                    }
                })
                .or_insert(state);
        }
    }

    let mut enumerator = Enumerator {
        variants,
        reference,
        segment_start,
        segment_end,
        max_states,
        squash_ploidy,
        choices: Vec::with_capacity(variants.len()),
        states: HashMap::new(),
        visited: 0,
    };
    enumerator.visit(0);
    enumerator.states
}

fn exact_signature(variant: &Variant) -> (usize, Vec<u8>, Vec<Vec<u8>>, [usize; 2]) {
    let mut gt = variant.gt;
    if !variant.phased && gt[1] < gt[0] {
        gt.swap(0, 1);
    }
    (
        variant.start,
        variant.reference.clone(),
        variant.alternates.clone(),
        gt,
    )
}

fn fallback_exact(
    truth_indices: &[usize],
    query_indices: &[usize],
    truth: &[Variant],
    query: &[Variant],
    truth_tp: &mut [bool],
    query_tp: &mut [bool],
) {
    let mut query_by_signature: HashMap<_, Vec<usize>> = HashMap::new();
    for index in query_indices {
        query_by_signature
            .entry(exact_signature(&query[*index]))
            .or_default()
            .push(*index);
    }
    for truth_index in truth_indices {
        if let Some(query_matches) =
            query_by_signature.get_mut(&exact_signature(&truth[*truth_index]))
            && let Some(query_index) = query_matches.pop()
        {
            truth_tp[*truth_index] = true;
            query_tp[query_index] = true;
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn match_cluster(
    cluster: &[TaggedVariant],
    truth: &[Variant],
    query: &[Variant],
    reference: &[u8],
    max_states: usize,
    squash_ploidy: bool,
    truth_tp: &mut [bool],
    query_tp: &mut [bool],
) {
    let truth_indices: Vec<usize> = cluster
        .iter()
        .filter_map(|tagged| matches!(tagged.side, Side::Truth).then_some(tagged.index))
        .collect();
    let query_indices: Vec<usize> = cluster
        .iter()
        .filter_map(|tagged| matches!(tagged.side, Side::Query).then_some(tagged.index))
        .collect();
    if truth_indices.is_empty() || query_indices.is_empty() {
        return;
    }

    let cluster_start = cluster
        .iter()
        .map(|variant| variant.start)
        .min()
        .unwrap_or(0);
    let cluster_end = cluster
        .iter()
        .map(|variant| variant.end)
        .max()
        .unwrap_or(cluster_start);
    let segment_start = cluster_start.saturating_sub(64);
    let segment_end = min(reference.len(), cluster_end.saturating_add(64));
    let truth_variants: Vec<&Variant> = truth_indices.iter().map(|index| &truth[*index]).collect();
    let query_variants: Vec<&Variant> = query_indices.iter().map(|index| &query[*index]).collect();

    let estimated_truth_states = truth_variants.iter().fold(1usize, |states, variant| {
        states.saturating_mul(1 + orientations(variant, squash_ploidy).len())
    });
    let estimated_query_states = query_variants.iter().fold(1usize, |states, variant| {
        states.saturating_mul(1 + orientations(variant, squash_ploidy).len())
    });
    if estimated_truth_states > max_states || estimated_query_states > max_states {
        if !squash_ploidy {
            fallback_exact(
                &truth_indices,
                &query_indices,
                truth,
                query,
                truth_tp,
                query_tp,
            );
        }
        return;
    }

    let truth_states = enumerate_states(
        &truth_variants,
        reference,
        segment_start,
        segment_end,
        max_states,
        squash_ploidy,
    );
    let query_states = enumerate_states(
        &query_variants,
        reference,
        segment_start,
        segment_end,
        max_states,
        squash_ploidy,
    );
    let mut best: Option<(&SideState, &SideState)> = None;
    for (haplotypes, truth_state) in &truth_states {
        let Some(query_state) = query_states.get(haplotypes) else {
            continue;
        };
        let score = truth_state.included + query_state.included;
        let delta = truth_state.included.abs_diff(query_state.included);
        let replace = best.is_none_or(|(old_truth, old_query)| {
            let old_score = old_truth.included + old_query.included;
            let old_delta = old_truth.included.abs_diff(old_query.included);
            // Equal included counts and imbalance can still assign different
            // TP records to variant classes. Resolve remaining ties
            // deterministically, independent of HashMap's randomized traversal.
            score > old_score
                || (score == old_score && delta < old_delta)
                || (score == old_score
                    && delta == old_delta
                    && (&truth_state.selected, &query_state.selected)
                        < (&old_truth.selected, &old_query.selected))
        });
        if replace {
            best = Some((truth_state, query_state));
        }
    }
    if let Some((truth_state, query_state)) = best {
        for (selected, index) in truth_state.selected.iter().zip(&truth_indices) {
            truth_tp[*index] = *selected;
        }
        for (selected, index) in query_state.selected.iter().zip(&query_indices) {
            query_tp[*index] = *selected;
        }
    }
}

fn common_prefix(reference: &[u8], alternate: &[u8], protected_suffix: usize) -> usize {
    let limit = min(reference.len(), alternate.len()).saturating_sub(protected_suffix);
    (0..limit)
        .take_while(|index| reference[*index] == alternate[*index])
        .count()
}

fn common_suffix(reference: &[u8], alternate: &[u8], protected_prefix: usize) -> usize {
    let limit = min(reference.len(), alternate.len()).saturating_sub(protected_prefix);
    (0..limit)
        .take_while(|offset| {
            reference[reference.len() - 1 - offset] == alternate[alternate.len() - 1 - offset]
        })
        .count()
}

fn trimmed_edit(variant: &Variant, allele_index: usize, left_first: bool) -> Option<AlleleEdit> {
    let alternate = variant.alternates.get(allele_index.checked_sub(1)?)?;
    if alternate == b"*" {
        return None;
    }
    let (leading, trailing) = if left_first {
        let leading = common_prefix(&variant.reference, alternate, 0);
        (
            leading,
            common_suffix(&variant.reference, alternate, leading),
        )
    } else {
        let trailing = common_suffix(&variant.reference, alternate, 0);
        (
            common_prefix(&variant.reference, alternate, trailing),
            trailing,
        )
    };
    Some(AlleleEdit {
        start: variant.start + leading,
        end: variant.end.saturating_sub(trailing),
        alternate: alternate[leading..alternate.len().saturating_sub(trailing)].to_vec(),
    })
}

fn prepare_variants(variants: &[Variant]) -> Vec<PreparedVariant> {
    let mut overlap_indices = vec![Vec::new(); variants.len()];
    let mut active: Vec<usize> = Vec::new();
    for (index, variant) in variants.iter().enumerate() {
        active.retain(|other| {
            variants[*other].chrom == variant.chrom && variants[*other].end > variant.start
        });
        for other in &active {
            if variants[*other].start < variant.end {
                overlap_indices[index].push(*other);
                overlap_indices[*other].push(index);
            }
        }
        active.push(index);
    }

    variants
        .iter()
        .enumerate()
        .map(|(current_index, current)| {
            let mut strip_leading = 0usize;
            let mut strip_trailing = 0usize;
            for alternate in &current.alternates {
                if alternate == b"*" {
                    continue;
                }
                strip_leading = max(
                    strip_leading,
                    common_prefix(&current.reference, alternate, 0),
                );
                strip_trailing = max(
                    strip_trailing,
                    common_suffix(&current.reference, alternate, 0),
                );
            }

            let overlapping: Vec<&Variant> = overlap_indices[current_index]
                .iter()
                .map(|index| &variants[*index])
                .collect();
            let left_first = if overlapping.is_empty() || strip_leading == 0 || strip_trailing == 0
            {
                true
            } else {
                let left_resolved = overlapping
                    .iter()
                    .filter(|other| {
                        let overlap = other.end.saturating_sub(current.start);
                        overlap > 0 && overlap <= strip_leading
                    })
                    .count();
                let right_resolved = overlapping
                    .iter()
                    .filter(|other| {
                        let overlap = current.end.saturating_sub(other.start);
                        overlap > 0 && overlap < strip_trailing
                    })
                    .count();
                left_resolved > right_resolved
            };

            let edits: Vec<Option<Rc<AlleleEdit>>> = current
                .alternates
                .iter()
                .enumerate()
                .map(|(index, _)| trimmed_edit(current, index + 1, left_first).map(Rc::new))
                .collect();
            let called_edits: Vec<&Rc<AlleleEdit>> = current
                .gt
                .iter()
                .filter_map(|allele| {
                    allele
                        .checked_sub(1)
                        .and_then(|index| edits.get(index))
                        .and_then(Option::as_ref)
                })
                .collect();
            let start = called_edits
                .iter()
                .map(|edit| edit.start)
                .min()
                .unwrap_or(current.start);
            let end = called_edits
                .iter()
                .map(|edit| edit.end)
                .max()
                .unwrap_or(current.end);
            PreparedVariant { start, end, edits }
        })
        .collect()
}

fn better_stream_path(candidate: &StreamPath, incumbent: &StreamPath) -> bool {
    let candidate_size = candidate.query.included.len + candidate.truth.included.len;
    let incumbent_size = incumbent.query.included.len + incumbent.truth.included.len;
    if candidate_size != incumbent_size {
        return candidate_size > incumbent_size;
    }
    let (Some(candidate_truth), Some(incumbent_truth)) = (
        candidate.truth.included.last(),
        incumbent.truth.included.last(),
    ) else {
        return false;
    };
    let candidate_delta = candidate
        .truth_since_sync
        .abs_diff(candidate.query_since_sync);
    let incumbent_delta = incumbent
        .truth_since_sync
        .abs_diff(incumbent.query_since_sync);
    if candidate_delta != incumbent_delta {
        return candidate_delta < incumbent_delta;
    }
    let candidate_sync = candidate.sync_points.last().copied().unwrap_or(0);
    let incumbent_sync = incumbent.sync_points.last().copied().unwrap_or(0);
    if candidate_sync != incumbent_sync {
        return candidate_sync > incumbent_sync;
    }
    candidate_truth.orientation[0] < incumbent_truth.orientation[0]
}

fn add_stream_path(
    paths: &mut BTreeMap<([PlaybackKey; 2], [PlaybackKey; 2]), StreamPath>,
    candidate: StreamPath,
) {
    let key = candidate.key();
    match paths.entry(key) {
        std::collections::btree_map::Entry::Vacant(entry) => {
            entry.insert(candidate);
        }
        std::collections::btree_map::Entry::Occupied(mut entry) => {
            if better_stream_path(&candidate, entry.get()) {
                entry.insert(candidate);
            }
        }
    }
}

fn next_stream_variant(path: &StreamHalfPath, variants: &[PreparedVariant]) -> Option<usize> {
    let next_index = (path.variant_index + 1) as usize;
    let next = variants.get(next_index)?;
    if next.start as isize <= path.position() + 1
        || (path.wants_future_variant_bases() && next.start <= path.variant_end_position)
    {
        Some(next_index)
    } else {
        None
    }
}

fn branch_stream_variant(
    path: &StreamPath,
    query_side: bool,
    index: usize,
    variants: &[Variant],
    prepared: &[PreparedVariant],
    squash_ploidy: bool,
) -> Vec<StreamPath> {
    let mut parent = path.clone();
    parent.prepare_sync();
    let mut branches = Vec::new();

    let mut exclude = parent.clone();
    if query_side {
        exclude.query.exclude(index, &prepared[index]);
    } else {
        exclude.truth.exclude(index, &prepared[index]);
    }
    branches.push(exclude);

    for orientation in orientations(&variants[index], squash_ploidy) {
        let half = if query_side {
            &parent.query
        } else {
            &parent.truth
        };
        if !half.is_new(&prepared[index], orientation) {
            continue;
        }
        let mut include = parent.clone();
        if query_side {
            include.query.include(index, &prepared[index], orientation);
            include.query_since_sync += 1;
        } else {
            include.truth.include(index, &prepared[index], orientation);
            include.truth_since_sync += 1;
        }
        branches.push(include);
    }
    branches
}

fn future_stream_position(
    path: &StreamHalfPath,
    variants: &[PreparedVariant],
    end: usize,
) -> usize {
    variants
        .get((path.variant_index + 1) as usize)
        .map(|variant| variant.start)
        .unwrap_or(end.saturating_sub(1))
}

fn skip_stream_to_next_variant(
    path: &mut StreamPath,
    query: &[PreparedVariant],
    truth: &[PreparedVariant],
    template_len: usize,
) {
    let next_query = future_stream_position(&path.query, query, template_len);
    let next_truth = future_stream_position(&path.truth, truth, template_len);
    let next_position =
        min(min(next_query, next_truth), template_len.saturating_sub(1)).saturating_sub(1);
    if next_position as isize > path.query.position() {
        path.query.move_forward(next_position, template_len);
        path.truth.move_forward(next_position, template_len);
    }
}

fn stream_match_slice(
    truth: &[Variant],
    query: &[Variant],
    reference: &[u8],
    max_paths: usize,
    squash_ploidy: bool,
    truth_tp: &mut [bool],
    query_tp: &mut [bool],
) -> bool {
    if truth.is_empty() || query.is_empty() || reference.is_empty() {
        return false;
    }
    let prepared_truth = prepare_variants(truth);
    let prepared_query = prepare_variants(query);
    let mut paths = BTreeMap::new();
    add_stream_path(&mut paths, StreamPath::new());
    let mut best: Option<StreamPath> = None;
    let mut iterations_since_sync = 0usize;

    while let Some((_, mut head)) = paths.pop_first() {
        iterations_since_sync += 1;
        if paths.is_empty() {
            iterations_since_sync = 0;
        } else if paths.len() > max_paths || iterations_since_sync > 10_000_000 {
            return true;
        }

        if let Some(index) = next_stream_variant(&head.query, &prepared_query) {
            for branch in branch_stream_variant(
                &head,
                true,
                index,
                query,
                &prepared_query,
                squash_ploidy,
            ) {
                add_stream_path(&mut paths, branch);
            }
            continue;
        }
        if let Some(index) = next_stream_variant(&head.truth, &prepared_truth) {
            for branch in branch_stream_variant(
                &head,
                false,
                index,
                truth,
                &prepared_truth,
                squash_ploidy,
            ) {
                add_stream_path(&mut paths, branch);
            }
            continue;
        }

        head.step(reference.len());
        if head.in_sync() {
            if head.has_no_op() {
                continue;
            }
            skip_stream_to_next_variant(
                &mut head,
                &prepared_query,
                &prepared_truth,
                reference.len(),
            );
        }
        if !head.matches(reference) {
            continue;
        }
        if head.finished() {
            if head.has_no_op() {
                continue;
            }
            head.prepare_sync();
            if best
                .as_ref()
                .is_none_or(|incumbent| better_stream_path(&head, incumbent))
            {
                best = Some(head);
            }
        } else {
            add_stream_path(&mut paths, head);
        }
    }

    if let Some(best) = best {
        best.truth.included.for_each_reverse(|included| {
            truth_tp[included.index] = true;
        });
        best.query.included.for_each_reverse(|included| {
            query_tp[included.index] = true;
        });
    }
    false
}

/// Partition sorted truth & query slices on one contig into independent ranges
/// separated by variant-free gaps of at least `SAFE_CHUNK_GAP` bp.
fn partition_contig_chunks(
    truth: &[Variant],
    query: &[Variant],
) -> Vec<((usize, usize), (usize, usize))> {
    if truth.is_empty() || query.is_empty() {
        return Vec::new();
    }
    if truth.len() + query.len() < MIN_VARIANTS_FOR_CHUNKING {
        return vec![((0, truth.len()), (0, query.len()))];
    }

    // Target roughly ~500 variants per chunk, cutting only at safe gaps.
    // Finer chunks improve Rayon load balance and minimize PASS re-matching
    // when only a small fraction of query calls are filtered.
    let target_chunk_variants = 500usize;
    let mut chunks = Vec::new();
    let (mut t_start, mut q_start) = (0usize, 0usize);
    let (mut ti, mut qi) = (0usize, 0usize);
    let mut running_end = 0usize;
    let mut has_any = false;

    while ti < truth.len() || qi < query.len() {
        let take_truth = match (truth.get(ti), query.get(qi)) {
            (Some(t), Some(q)) => t.start <= q.start,
            (Some(_), None) => true,
            (None, Some(_)) => false,
            (None, None) => break,
        };
        let (v_start, v_end) = if take_truth {
            (truth[ti].start, truth[ti].end)
        } else {
            (query[qi].start, query[qi].end)
        };

        let chunk_count = (ti - t_start) + (qi - q_start);
        if has_any
            && chunk_count >= target_chunk_variants
            && v_start > running_end.saturating_add(SAFE_CHUNK_GAP)
        {
            if ti > t_start && qi > q_start {
                chunks.push(((t_start, ti), (q_start, qi)));
            }
            t_start = ti;
            q_start = qi;
            running_end = 0;
        }

        running_end = max(running_end, v_end);
        has_any = true;
        if take_truth {
            ti += 1;
        } else {
            qi += 1;
        }
    }

    if ti > t_start && qi > q_start {
        chunks.push(((t_start, ti), (q_start, qi)));
    }
    chunks
}

fn match_contig_slice_with_fallback(
    truth: &[Variant],
    query: &[Variant],
    reference: &[u8],
    max_paths: usize,
    squash_ploidy: bool,
) -> (Vec<bool>, Vec<bool>) {
    let mut truth_tp = vec![false; truth.len()];
    let mut query_tp = vec![false; query.len()];
    if truth.is_empty() || query.is_empty() {
        return (truth_tp, query_tp);
    }

    let exceeded = stream_match_slice(
        truth,
        query,
        reference,
        max_paths,
        squash_ploidy,
        &mut truth_tp,
        &mut query_tp,
    );
    if exceeded {
        truth_tp.fill(false);
        query_tp.fill(false);
        for cluster in make_clusters(truth, query, 50) {
            match_cluster(
                &cluster,
                truth,
                query,
                reference,
                max(max_paths, 1_000_000),
                squash_ploidy,
                &mut truth_tp,
                &mut query_tp,
            );
        }
    }
    (truth_tp, query_tp)
}

#[cfg(test)]
fn match_contig(
    truth: &[Variant],
    query: &[Variant],
    reference: &[u8],
    max_paths: usize,
    squash_ploidy: bool,
) -> (Vec<bool>, Vec<bool>) {
    let mut truth_tp = vec![false; truth.len()];
    let mut query_tp = vec![false; query.len()];
    if truth.is_empty() || query.is_empty() {
        return (truth_tp, query_tp);
    }

    let chunks = partition_contig_chunks(truth, query);
    if chunks.len() <= 1 {
        return match_contig_slice_with_fallback(truth, query, reference, max_paths, squash_ploidy);
    }

    type ChunkMatch = ((usize, usize), (usize, usize), Vec<bool>, Vec<bool>);
    let results: Vec<ChunkMatch> = chunks
        .into_par_iter()
        .map(|((ts, te), (qs, qe))| {
            let (t_res, q_res) = match_contig_slice_with_fallback(
                &truth[ts..te],
                &query[qs..qe],
                reference,
                max_paths,
                squash_ploidy,
            );
            ((ts, te), (qs, qe), t_res, q_res)
        })
        .collect();

    for ((ts, te), (qs, qe), t_res, q_res) in results {
        truth_tp[ts..te].copy_from_slice(&t_res);
        query_tp[qs..qe].copy_from_slice(&q_res);
    }
    (truth_tp, query_tp)
}

/// Mark remaining unmatched truth FNs and query FPs that overlap the same local
/// reference locus as `MatchKind::LocalMatch` (`BK=lm` -> `FP.al`).
fn mark_local_matches(
    truth: &[Variant],
    query: &[Variant],
    truth_outcomes: &mut [CallOutcome],
    query_outcomes: &mut [CallOutcome],
) {
    // Collect intervals of remaining unmatched truth FNs (sorted by start).
    let mut fn_intervals: Vec<(usize, usize, usize)> = Vec::new();
    for (idx, (v, out)) in truth.iter().zip(truth_outcomes.iter()).enumerate() {
        if out.decision == Decision::Fn && out.kind == MatchKind::None {
            let (s, e, _) = v.region_span();
            fn_intervals.push((s, e.max(s + 1), idx));
        }
    }
    if fn_intervals.is_empty() {
        return;
    }
    fn_intervals.sort_unstable_by_key(|&(s, e, _)| (s, e));

    // Prefix maximum end for O(log N) overlap queries against fn_intervals.
    let mut prefix_max_end = Vec::with_capacity(fn_intervals.len());
    let mut max_end = 0usize;
    for &(_, e, _) in &fn_intervals {
        max_end = max_end.max(e);
        prefix_max_end.push(max_end);
    }

    let mut matched_truth = vec![false; fn_intervals.len()];
    for (v, out) in query.iter().zip(query_outcomes.iter_mut()) {
        if out.decision != Decision::Fp || out.kind != MatchKind::None {
            continue;
        }
        let (qs, qe_raw, _) = v.region_span();
        let qe = qe_raw.max(qs + 1);
        // Any fn_interval overlapping [qs, qe) has s < qe and e > qs.
        let upper = fn_intervals.partition_point(|&(s, _, _)| s < qe);
        let mut hit = false;
        let mut i = upper;
        while i > 0 {
            i -= 1;
            if prefix_max_end[i] <= qs {
                break;
            }
            if fn_intervals[i].1 > qs {
                hit = true;
                matched_truth[i] = true;
            }
        }
        if hit {
            out.kind = MatchKind::LocalMatch;
        }
    }

    for (flag, &(_, _, truth_idx)) in matched_truth.iter().zip(&fn_intervals) {
        if *flag {
            truth_outcomes[truth_idx].kind = MatchKind::LocalMatch;
        }
    }
}

fn default_truth_outcome(variant: &Variant, conf_bed: Option<&BedRegions>) -> CallOutcome {
    let (ts, te, is_ins) = variant.region_span();
    let in_conf = conf_bed.is_none_or(|bed| bed.matches_variant(&variant.chrom, ts, te, is_ins));
    CallOutcome {
        decision: if in_conf { Decision::Fn } else { Decision::Unk },
        kind: MatchKind::None,
        in_conf,
    }
}

fn default_query_outcome(variant: &Variant, conf_bed: Option<&BedRegions>) -> CallOutcome {
    let (qs, qe, is_ins) = variant.region_span();
    let in_conf = conf_bed.is_none_or(|bed| bed.matches_variant(&variant.chrom, qs, qe, is_ins));
    CallOutcome {
        decision: if in_conf { Decision::Fp } else { Decision::Unk },
        kind: MatchKind::None,
        in_conf,
    }
}

/// Run GA4GH classification on one independent safe-gap chunk.
///
/// In standard diploid mode (`squash_ploidy = false`), runs the full 3-stage
/// pipeline (genotype-exact match, squash-ploidy `FP.gt`, local overlap `FP.al`).
/// In somatic / `--squash-ploidy` mode (`squash_ploidy = true`), Pass 1 matches
/// alleles regardless of zygosity (`BD=TP`, `BK=am`), skipping Pass 2 while
/// retaining Pass 3 (`BK=lm` / `FP.al`).
fn evaluate_chunk(
    truth: &[Variant],
    query: &[Variant],
    ref_seq: &[u8],
    conf_bed: Option<&BedRegions>,
    max_paths: usize,
    squash_ploidy: bool,
) -> (Vec<CallOutcome>, Vec<CallOutcome>) {
    let mut t_outcomes: Vec<CallOutcome> = truth
        .iter()
        .map(|v| default_truth_outcome(v, conf_bed))
        .collect();
    let mut q_outcomes: Vec<CallOutcome> = query
        .iter()
        .map(|v| default_query_outcome(v, conf_bed))
        .collect();

    if truth.is_empty() || query.is_empty() {
        return (t_outcomes, q_outcomes);
    }

    // Pass 1: Haplotype matching (genotype-exact by default, or allele-level
    // when `--squash-ploidy` is enabled).
    let (t_tp, q_tp) =
        match_contig_slice_with_fallback(truth, query, ref_seq, max_paths, squash_ploidy);
    let tp_kind = if squash_ploidy {
        MatchKind::AlleleMatch
    } else {
        MatchKind::GenotypeMatch
    };
    for (i, &matched) in t_tp.iter().enumerate() {
        if matched && t_outcomes[i].in_conf {
            t_outcomes[i].decision = Decision::Tp;
            t_outcomes[i].kind = tp_kind;
        }
    }
    for (i, &matched) in q_tp.iter().enumerate() {
        if matched && q_outcomes[i].in_conf {
            q_outcomes[i].decision = Decision::Tp;
            q_outcomes[i].kind = tp_kind;
        }
    }

    // Pass 2: Squash-ploidy allele matching on remaining unmatched in-CONF
    // variants to classify genotype mismatches (BK=am -> FP.gt). Skipped when
    // Pass 1 already ran with `squash_ploidy = true`.
    if !squash_ploidy {
        let rem_t_idx: Vec<usize> = t_tp
            .iter()
            .enumerate()
            .filter_map(|(i, &m)| (!m && t_outcomes[i].in_conf).then_some(i))
            .collect();
        let rem_q_idx: Vec<usize> = q_tp
            .iter()
            .enumerate()
            .filter_map(|(i, &m)| (!m && q_outcomes[i].in_conf).then_some(i))
            .collect();
        if !rem_t_idx.is_empty() && !rem_q_idx.is_empty() {
            let rem_truth: Vec<Variant> = rem_t_idx.iter().map(|&i| truth[i].clone()).collect();
            let rem_query: Vec<Variant> = rem_q_idx.iter().map(|&i| query[i].clone()).collect();
            let (t_am, q_am) =
                match_contig_slice_with_fallback(&rem_truth, &rem_query, ref_seq, max_paths, true);
            for (&orig_i, &matched) in rem_t_idx.iter().zip(&t_am) {
                if matched {
                    t_outcomes[orig_i].kind = MatchKind::AlleleMatch;
                }
            }
            for (&orig_i, &matched) in rem_q_idx.iter().zip(&q_am) {
                if matched {
                    q_outcomes[orig_i].kind = MatchKind::AlleleMatch;
                }
            }
        }
    }

    // Pass 3: Local overlapping mismatch (BK=lm -> FP.al).
    mark_local_matches(truth, query, &mut t_outcomes, &mut q_outcomes);

    (t_outcomes, q_outcomes)
}

struct ChunkDualOutcomes {
    t_range: (usize, usize),
    q_range: (usize, usize),
    all_t: Vec<CallOutcome>,
    all_q: Vec<CallOutcome>,
    pass_t: Vec<CallOutcome>,
    /// `(local_q_idx_within_contig, outcome)` for PASS query records in `q_range`.
    pass_q: Vec<(usize, CallOutcome)>,
}

struct ContigDualOutcomes {
    all_t: Vec<(usize, CallOutcome)>,
    all_q: Vec<(usize, CallOutcome)>,
    pass_t: Vec<(usize, CallOutcome)>,
    /// `(orig_query_index, outcome)` for PASS query records on this contig.
    pass_q: Vec<(usize, CallOutcome)>,
}

/// Evaluate `ALL` and `PASS` together in a single pass per contig:
/// - Each reference contig is loaded once from FASTA.
/// - Safe-gap chunks containing only `PASS` query calls reuse their `ALL`
///   outcomes directly for `PASS` with zero duplicate haplotype matching.
/// - Only chunks containing at least one non-`PASS` query call are re-matched
///   on their `PASS`-filtered subset.
fn evaluate_fused(
    truth: &[Variant],
    query: &[Variant],
    reference: &ReferenceFasta,
    conf_bed: Option<&BedRegions>,
    pass_only: bool,
    max_paths: usize,
    squash_ploidy: bool,
) -> Result<Vec<EvalPassResult>> {
    let mut truth_by_contig: HashMap<&str, Vec<usize>> = HashMap::new();
    for (idx, v) in truth.iter().enumerate() {
        truth_by_contig
            .entry(v.chrom.as_str())
            .or_default()
            .push(idx);
    }

    // When `pass_only` is requested, restrict query indices up front.
    let active_query_indices: Vec<usize> = if pass_only {
        query
            .iter()
            .enumerate()
            .filter_map(|(i, v)| v.is_pass.then_some(i))
            .collect()
    } else {
        (0..query.len()).collect()
    };

    let mut query_by_contig: HashMap<&str, Vec<usize>> = HashMap::new();
    for &orig_q_idx in &active_query_indices {
        query_by_contig
            .entry(query[orig_q_idx].chrom.as_str())
            .or_default()
            .push(orig_q_idx);
    }

    let mut contigs: Vec<&str> = truth_by_contig
        .keys()
        .chain(query_by_contig.keys())
        .copied()
        .collect();
    contigs.sort_unstable();
    contigs.dedup();

    // Sort contigs largest-first so Rayon load-balances big chromosomes immediately.
    contigs.sort_by(|a, b| {
        let len_a = truth_by_contig.get(a).map_or(0, Vec::len)
            + query_by_contig.get(a).map_or(0, Vec::len);
        let len_b = truth_by_contig.get(b).map_or(0, Vec::len)
            + query_by_contig.get(b).map_or(0, Vec::len);
        len_b.cmp(&len_a).then_with(|| a.cmp(b))
    });

    let contig_results: Result<Vec<ContigDualOutcomes>> = contigs
        .par_iter()
        .map(|&contig| {
            let t_indices = truth_by_contig
                .get(contig)
                .map(Vec::as_slice)
                .unwrap_or(&[]);
            let q_orig_indices = query_by_contig
                .get(contig)
                .map(Vec::as_slice)
                .unwrap_or(&[]);

            let contig_truth: Vec<Variant> =
                t_indices.iter().map(|&i| truth[i].clone()).collect();
            let contig_query: Vec<Variant> = q_orig_indices
                .iter()
                .map(|&i| query[i].clone())
                .collect();

            let mut all_t: Vec<CallOutcome> = contig_truth
                .iter()
                .map(|v| default_truth_outcome(v, conf_bed))
                .collect();
            let mut all_q: Vec<CallOutcome> = contig_query
                .iter()
                .map(|v| default_query_outcome(v, conf_bed))
                .collect();
            let mut pass_t = all_t.clone();
            let mut pass_q: Vec<Option<CallOutcome>> = contig_query
                .iter()
                .zip(&all_q)
                .map(|(v, &out)| v.is_pass.then_some(out))
                .collect();

            if !contig_truth.is_empty() && !contig_query.is_empty() {
                let ref_seq = reference.fetch_contig(contig).with_context(|| {
                    format!("loading reference contig '{contig}' for matching")
                })?;

                let chunks = partition_contig_chunks(&contig_truth, &contig_query);
                let chunk_outcomes: Vec<ChunkDualOutcomes> = chunks
                    .into_par_iter()
                    .map(|((ts, te), (qs, qe))| {
                        let t_slice = &contig_truth[ts..te];
                        let q_slice = &contig_query[qs..qe];
                        let (c_all_t, c_all_q) = evaluate_chunk(
                            t_slice,
                            q_slice,
                            &ref_seq,
                            conf_bed,
                            max_paths,
                            squash_ploidy,
                        );

                        if pass_only {
                            return ChunkDualOutcomes {
                                t_range: (ts, te),
                                q_range: (qs, qe),
                                all_t: c_all_t,
                                all_q: c_all_q,
                                pass_t: Vec::new(),
                                pass_q: Vec::new(),
                            };
                        }

                        let has_filtered = q_slice.iter().any(|v| !v.is_pass);
                        if !has_filtered {
                            let c_pass_t = c_all_t.clone();
                            let c_pass_q = (qs..qe)
                                .zip(c_all_q.iter().copied())
                                .collect();
                            ChunkDualOutcomes {
                                t_range: (ts, te),
                                q_range: (qs, qe),
                                all_t: c_all_t,
                                all_q: c_all_q,
                                pass_t: c_pass_t,
                                pass_q: c_pass_q,
                            }
                        } else {
                            let pass_local: Vec<usize> = (qs..qe)
                                .filter(|&idx| contig_query[idx].is_pass)
                                .collect();
                            let pass_q_vars: Vec<Variant> = pass_local
                                .iter()
                                .map(|&idx| contig_query[idx].clone())
                                .collect();
                            let (c_pass_t, c_pass_q_out) = evaluate_chunk(
                                t_slice,
                                &pass_q_vars,
                                &ref_seq,
                                conf_bed,
                                max_paths,
                                squash_ploidy,
                            );
                            let c_pass_q = pass_local.into_iter().zip(c_pass_q_out).collect();
                            ChunkDualOutcomes {
                                t_range: (ts, te),
                                q_range: (qs, qe),
                                all_t: c_all_t,
                                all_q: c_all_q,
                                pass_t: c_pass_t,
                                pass_q: c_pass_q,
                            }
                        }
                    })
                    .collect();

                for ch in chunk_outcomes {
                    let (ts, te) = ch.t_range;
                    let (qs, qe) = ch.q_range;
                    all_t[ts..te].copy_from_slice(&ch.all_t);
                    all_q[qs..qe].copy_from_slice(&ch.all_q);
                    if !pass_only {
                        pass_t[ts..te].copy_from_slice(&ch.pass_t);
                        for (local_q_idx, out) in ch.pass_q {
                            pass_q[local_q_idx] = Some(out);
                        }
                    }
                }
            }

            let mapped_all_t = t_indices.iter().copied().zip(all_t).collect();
            let mapped_all_q = q_orig_indices.iter().copied().zip(all_q).collect();
            let mapped_pass_t = if pass_only {
                Vec::new()
            } else {
                t_indices.iter().copied().zip(pass_t).collect()
            };
            let mapped_pass_q = if pass_only {
                Vec::new()
            } else {
                q_orig_indices
                    .iter()
                    .copied()
                    .zip(pass_q)
                    .filter_map(|(orig_i, maybe_out)| maybe_out.map(|o| (orig_i, o)))
                    .collect()
            };

            Ok(ContigDualOutcomes {
                all_t: mapped_all_t,
                all_q: mapped_all_q,
                pass_t: mapped_pass_t,
                pass_q: mapped_pass_q,
            })
        })
        .collect();

    let default_t = CallOutcome {
        decision: Decision::Fn,
        kind: MatchKind::None,
        in_conf: true,
    };
    let default_q = CallOutcome {
        decision: Decision::Fp,
        kind: MatchKind::None,
        in_conf: true,
    };

    if pass_only {
        let mut pass_t_out = vec![default_t; truth.len()];
        let mut pass_q_by_orig: Vec<Option<CallOutcome>> = vec![None; query.len()];
        for contig_out in contig_results? {
            for (idx, out) in contig_out.all_t {
                pass_t_out[idx] = out;
            }
            for (orig_q, out) in contig_out.all_q {
                pass_q_by_orig[orig_q] = Some(out);
            }
        }
        let pass_q_out: Vec<CallOutcome> = active_query_indices
            .iter()
            .map(|&orig_q| pass_q_by_orig[orig_q].unwrap_or(default_q))
            .collect();
        return Ok(vec![EvalPassResult {
            filter_name: "PASS",
            truth_outcomes: pass_t_out,
            query_indices: active_query_indices,
            query_outcomes: pass_q_out,
        }]);
    }

    let mut all_t_out = vec![default_t; truth.len()];
    let mut all_q_out = vec![default_q; query.len()];
    let mut pass_t_out = vec![default_t; truth.len()];
    let mut pass_q_by_orig: Vec<Option<CallOutcome>> = vec![None; query.len()];

    for contig_out in contig_results? {
        for (idx, out) in contig_out.all_t {
            all_t_out[idx] = out;
        }
        for (orig_q, out) in contig_out.all_q {
            all_q_out[orig_q] = out;
        }
        for (idx, out) in contig_out.pass_t {
            pass_t_out[idx] = out;
        }
        for (orig_q, out) in contig_out.pass_q {
            pass_q_by_orig[orig_q] = Some(out);
        }
    }

    let pass_query_indices: Vec<usize> = query
        .iter()
        .enumerate()
        .filter_map(|(i, v)| v.is_pass.then_some(i))
        .collect();
    let pass_q_out: Vec<CallOutcome> = pass_query_indices
        .iter()
        .map(|&orig_q| pass_q_by_orig[orig_q].unwrap_or(default_q))
        .collect();

    Ok(vec![
        EvalPassResult {
            filter_name: "ALL",
            truth_outcomes: all_t_out,
            query_indices: (0..query.len()).collect(),
            query_outcomes: all_q_out,
        },
        EvalPassResult {
            filter_name: "PASS",
            truth_outcomes: pass_t_out,
            query_indices: pass_query_indices,
            query_outcomes: pass_q_out,
        },
    ])
}

/// Run full GA4GH / `hap.py`-compatible benchmarking.
pub fn run_benchmark(
    truth: Vec<Variant>,
    query_raw: Vec<Variant>,
    reference: &ReferenceFasta,
    conf_bed: Option<&BedRegions>,
    pass_only: bool,
    max_paths: usize,
    squash_ploidy: bool,
) -> Result<BenchmarkResult> {
    let query = decompose_query_variants(query_raw);

    // Restrict contigs to those present in the reference (or present in truth/query).
    let mut evaluated_contigs: HashSet<String> = HashSet::new();
    for v in &truth {
        if reference.has_contig(&v.chrom) {
            evaluated_contigs.insert(v.chrom.clone());
        }
    }
    if evaluated_contigs.is_empty() {
        for v in &query {
            if reference.has_contig(&v.chrom) {
                evaluated_contigs.insert(v.chrom.clone());
            }
        }
    }

    // Filter out variants on contigs missing from the reference.
    let truth: Vec<Variant> = truth
        .into_iter()
        .filter(|v| reference.has_contig(&v.chrom))
        .collect();
    let query: Vec<Variant> = query
        .into_iter()
        .filter(|v| reference.has_contig(&v.chrom))
        .collect();

    let passes = evaluate_fused(
        &truth,
        &query,
        reference,
        conf_bed,
        pass_only,
        max_paths,
        squash_ploidy,
    )?;

    Ok(BenchmarkResult {
        truth,
        query,
        evaluated_contigs,
        passes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vcf::{VcfLoadOptions, VariantType, load_variants};
    use std::fs::File;
    use std::io::{BufRead, BufReader};
    use std::path::Path;

    fn variant(
        id: usize,
        start: usize,
        reference: &str,
        alternate: &str,
        gt: [usize; 2],
        phased: bool,
    ) -> Variant {
        Variant {
            id,
            chrom: "chr1".to_owned(),
            start,
            end: start + reference.len(),
            reference: reference.as_bytes().to_vec(),
            alternates: alternate
                .split(',')
                .map(|allele| allele.as_bytes().to_vec())
                .collect(),
            gt,
            phased,
            is_pass: true,
            filter: "PASS".to_owned(),
            qual: Some(50.0),
        }
    }

    fn decisions(
        reference: &str,
        truth: Vec<Variant>,
        query: Vec<Variant>,
    ) -> (Vec<bool>, Vec<bool>) {
        let mut truth_tp = vec![false; truth.len()];
        let mut query_tp = vec![false; query.len()];
        stream_match_slice(
            &truth,
            &query,
            reference.as_bytes(),
            100_000,
            false,
            &mut truth_tp,
            &mut query_tp,
        );
        (truth_tp, query_tp)
    }

    #[test]
    fn exact_snp_is_matched() {
        let truth = vec![variant(0, 2, "A", "G", [0, 1], false)];
        let query = truth.clone();
        assert_eq!(decisions("AAAAAA", truth, query), (vec![true], vec![true]));
    }

    #[test]
    fn mnv_and_two_snps_are_haplotype_equivalent() {
        let truth = vec![variant(0, 2, "AC", "GT", [1, 1], false)];
        let query = vec![
            variant(0, 2, "A", "G", [1, 1], false),
            variant(1, 3, "C", "T", [1, 1], false),
        ];
        assert_eq!(
            decisions("AAACAAAA", truth, query),
            (vec![true], vec![true, true])
        );
    }

    #[test]
    fn equal_length_mnv_is_counted_in_the_snp_class() {
        assert_eq!(
            variant(0, 2, "AC", "GT", [1, 1], false).variant_type(),
            VariantType::Snp
        );
    }

    #[test]
    fn repeat_shifted_insertions_are_haplotype_equivalent() {
        let truth = vec![variant(0, 1, "A", "AA", [1, 1], false)];
        let query = vec![variant(0, 3, "A", "AA", [1, 1], false)];
        assert_eq!(decisions("AAAAAA", truth, query), (vec![true], vec![true]));
    }

    #[test]
    fn unphased_heterozygotes_can_be_oriented_to_match() {
        let truth = vec![
            variant(0, 1, "A", "C", [1, 0], true),
            variant(1, 3, "A", "G", [0, 1], true),
        ];
        let query = vec![
            variant(0, 1, "A", "C", [0, 1], false),
            variant(1, 3, "A", "G", [0, 1], false),
        ];
        assert_eq!(
            decisions("AAAAAA", truth, query),
            (vec![true, true], vec![true, true])
        );
    }

    #[test]
    fn path_prefers_more_equivalent_records() {
        let truth = vec![variant(0, 1, "AA", "CC", [1, 1], false)];
        let query = vec![
            variant(0, 1, "A", "C", [1, 1], false),
            variant(1, 2, "A", "C", [1, 1], false),
        ];
        assert_eq!(
            decisions("AAAAAA", truth, query),
            (vec![true], vec![true, true])
        );
    }

    #[test]
    fn clusters_never_cross_contigs() {
        let truth = vec![
            variant(0, 1, "A", "C", [1, 1], false),
            Variant {
                chrom: "chr2".to_owned(),
                ..variant(1, 1, "A", "C", [1, 1], false)
            },
        ];
        let clusters = make_clusters(&truth, &[], 100);
        assert_eq!(clusters.len(), 2);
        assert_eq!(clusters[0][0].chrom, "chr1");
        assert_eq!(clusters[1][0].chrom, "chr2");
    }

    #[test]
    fn compound_het_at_distinct_loci_is_decomposed() {
        let input = vec![variant(0, 10, "AACAC", "A,AACACACAC", [1, 2], false)];
        let output = decompose_query_variants(input);
        assert_eq!(output.len(), 2);
        assert_eq!(output[0].reference, b"ACAC");
        assert_eq!(output[0].alternates, vec![Vec::<u8>::new()]);
        assert_eq!(output[1].reference, b"");
        assert_eq!(output[1].alternates, vec![b"ACAC".to_vec()]);
        assert!(output.iter().all(|variant| variant.gt == [0, 1]));
    }

    #[test]
    fn compound_het_at_same_locus_remains_multiallelic() {
        let input = vec![variant(0, 10, "C", "CA,CAA", [1, 2], false)];
        let output = decompose_query_variants(input);
        assert_eq!(output.len(), 1);
        assert_eq!(output[0].alternates, vec![b"CA".to_vec(), b"CAA".to_vec()]);
        assert_eq!(output[0].gt, [1, 2]);
    }

    #[test]
    fn spanning_deletion_allele_is_a_haplotype_skip() {
        let truth = vec![variant(0, 2, "A", "G,*", [1, 2], false)];
        let query = vec![variant(0, 2, "A", "G", [0, 1], false)];
        assert_eq!(decisions("AAAAAA", truth, query), (vec![true], vec![true]));
    }

    #[test]
    fn genotype_mismatch_and_allele_mismatch_are_classified_as_fp_gt_and_fp_al() {
        let mut refs = HashMap::new();
        refs.insert("chr1".to_owned(), b"AAACCCGGGTTTAAA".to_vec());
        let fasta = ReferenceFasta::from_map(refs);

        let truth = vec![
            variant(0, 1, "A", "G", [0, 1], false), // genotype mismatch (query has 1/1) -> FP.gt (am)
            variant(1, 5, "C", "T", [0, 1], false), // allele mismatch (query has C>A) -> FP.al (lm)
            variant(2, 10, "T", "C", [1, 1], false), // exact TP -> gm
        ];
        let query = vec![
            variant(0, 1, "A", "G", [1, 1], false),
            variant(1, 5, "C", "A", [0, 1], false),
            variant(2, 10, "T", "C", [1, 1], false),
            variant(3, 13, "A", "T", [0, 1], false), // pure FP -> None
        ];

        let res = run_benchmark(truth, query, &fasta, None, true, 50_000, false).unwrap();
        let pass = &res.passes[0];
        assert_eq!(pass.query_outcomes[0].decision, Decision::Fp);
        assert_eq!(pass.query_outcomes[0].kind, MatchKind::AlleleMatch);
        assert_eq!(pass.query_outcomes[1].decision, Decision::Fp);
        assert_eq!(pass.query_outcomes[1].kind, MatchKind::LocalMatch);
        assert_eq!(pass.query_outcomes[2].decision, Decision::Tp);
        assert_eq!(pass.query_outcomes[2].kind, MatchKind::GenotypeMatch);
        assert_eq!(pass.query_outcomes[3].decision, Decision::Fp);
        assert_eq!(pass.query_outcomes[3].kind, MatchKind::None);
    }

    #[test]
    fn filter_all_and_pass_and_conf_bed_unk_work_together() {
        let mut refs = HashMap::new();
        refs.insert("chr1".to_owned(), b"AAACCCGGGTTTAAACCC".to_vec());
        let fasta = ReferenceFasta::from_map(refs);

        // CONF covers [0, 10)
        let mut raw_bed = HashMap::new();
        raw_bed.insert("chr1".to_owned(), vec![(0, 10)]);
        let conf_bed = BedRegions::from_raw(raw_bed);

        let truth = vec![
            variant(0, 1, "A", "G", [0, 1], false), // in CONF
            variant(1, 5, "C", "T", [0, 1], false), // in CONF
        ];
        let mut filtered_tp = variant(1, 5, "C", "T", [0, 1], false);
        filtered_tp.is_pass = false;
        filtered_tp.filter = "LowQual".to_owned();

        let query = vec![
            variant(0, 1, "A", "G", [0, 1], false), // PASS TP in CONF
            filtered_tp,                            // LowQual TP in ALL, FN in PASS
            variant(2, 12, "A", "T", [0, 1], false), // PASS outside CONF -> UNK
        ];

        let res =
            run_benchmark(truth, query, &fasta, Some(&conf_bed), false, 50_000, false).unwrap();
        assert_eq!(res.passes.len(), 2);

        let all = &res.passes[0];
        assert_eq!(all.filter_name, "ALL");
        assert_eq!(all.truth_outcomes[0].decision, Decision::Tp);
        assert_eq!(all.truth_outcomes[1].decision, Decision::Tp);
        assert_eq!(all.query_outcomes[2].decision, Decision::Unk);

        let pass = &res.passes[1];
        assert_eq!(pass.filter_name, "PASS");
        assert_eq!(pass.truth_outcomes[0].decision, Decision::Tp);
        assert_eq!(pass.truth_outcomes[1].decision, Decision::Fn);
        assert_eq!(pass.query_indices, vec![0, 2]);
        assert_eq!(pass.query_outcomes[0].decision, Decision::Tp);
        assert_eq!(pass.query_outcomes[1].decision, Decision::Unk);
    }

    fn ga4gh_expected_counts(path: &Path) -> (usize, usize, usize, usize) {
        let mut counts = (0, 0, 0, 0);
        let file = File::open(path).unwrap();
        for line in BufReader::new(file).lines() {
            let line = line.unwrap();
            if line.starts_with('#') {
                continue;
            }
            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() < 11 {
                continue;
            }
            let keys: Vec<&str> = fields[8].split(':').collect();
            let Some(bd_index) = keys.iter().position(|key| *key == "BD") else {
                continue;
            };
            let truth = fields[9].split(':').nth(bd_index).unwrap_or(".");
            let query = fields[10].split(':').nth(bd_index).unwrap_or(".");
            match truth {
                "TP" => counts.0 += 1,
                "FN" => counts.1 += 1,
                _ => {}
            }
            match query {
                "TP" => counts.2 += 1,
                "FP" => counts.3 += 1,
                _ => {}
            }
        }
        counts
    }

    fn assert_ga4gh_fixture(stem: &str, query_sample_index: usize) {
        let resources =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/rtg_vcfeval/resources");
        let truth = load_variants(
            &resources.join(format!("{stem}_in_baseline.vcf")),
            &VcfLoadOptions::default(),
        )
        .unwrap();
        let query = load_variants(
            &resources.join(format!("{stem}_in_calls.vcf")),
            &VcfLoadOptions {
                sample_index: query_sample_index,
                ..Default::default()
            },
        )
        .unwrap();
        let fasta =
            ReferenceFasta::open(&resources.join(format!("{stem}_in_template.fa"))).unwrap();

        let clusters = make_clusters(&truth, &query, 50);
        let mut truth_tp = vec![false; truth.len()];
        let mut query_tp = vec![false; query.len()];
        for cluster in &clusters {
            let ref_seq = fasta.fetch_contig(&cluster[0].chrom).unwrap();
            match_cluster(
                cluster,
                &truth,
                &query,
                &ref_seq,
                1_000_000,
                false,
                &mut truth_tp,
                &mut query_tp,
            );
        }
        let actual = (
            truth_tp.iter().filter(|value| **value).count(),
            truth_tp.iter().filter(|value| !**value).count(),
            query_tp.iter().filter(|value| **value).count(),
            query_tp.iter().filter(|value| !**value).count(),
        );
        let expected = ga4gh_expected_counts(&resources.join(format!("{stem}_out_output.vcf")));
        assert_eq!(actual, expected, "{stem}");
    }

    #[test]
    fn squash_ploidy_treats_gt_mismatch_as_tp_and_emits_sompy_stats_csv() {
        let mut refs = HashMap::new();
        refs.insert("chr1".to_owned(), b"AAACCCGGGTTTAAA".to_vec());
        let fasta = ReferenceFasta::from_map(refs);

        let truth = vec![
            variant(0, 1, "A", "G", [0, 1], false),   // query has 1/1 -> TP under --squash-ploidy
            variant(1, 5, "C", "CA", [0, 1], false),  // indel 0/1 vs 1/1 -> TP under --squash-ploidy
            variant(2, 10, "T", "C", [0, 1], false),  // missed -> FN
        ];
        let query = vec![
            variant(0, 1, "A", "G", [1, 1], false),
            variant(1, 5, "C", "CA", [1, 1], false),
            variant(2, 13, "A", "T", [0, 1], false), // pure FP SNV
        ];

        let res = run_benchmark(truth, query, &fasta, None, true, 50_000, true).unwrap();
        let pass = &res.passes[0];
        assert_eq!(pass.query_outcomes[0].decision, Decision::Tp);
        assert_eq!(pass.query_outcomes[0].kind, MatchKind::AlleleMatch);
        assert_eq!(pass.query_outcomes[1].decision, Decision::Tp);
        assert_eq!(pass.query_outcomes[1].kind, MatchKind::AlleleMatch);
        assert_eq!(pass.query_outcomes[2].decision, Decision::Fp);
        assert_eq!(pass.truth_outcomes[2].decision, Decision::Fn);

        let tmp = std::env::temp_dir().join("happy_eval_test_sompy.stats.csv");
        crate::output::write_sompy_stats_csv(&tmp, &res, &fasta, None, "happy-eval --squash-ploidy")
            .unwrap();
        let text = std::fs::read_to_string(&tmp).unwrap();
        let _ = std::fs::remove_file(&tmp);

        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines.len(), 4);
        assert!(lines[0].starts_with(",type,total.truth,total.query,tp,fp,fn,unk,ambi,recall,"));
        assert!(lines[1].starts_with("0,indels,1,1,1,0,0,0,0,1.00000000,"));
        assert!(lines[2].starts_with("1,SNVs,2,2,1,1,1,0,0,0.50000000,"));
        assert!(lines[3].starts_with("2,records,3,3,2,1,1,0,0,0.66666667,"));
    }

    #[test]
    fn rtg_ga4gh_fixture_matches_decision_counts() {
        assert_ga4gh_fixture("vcfeval_ga4gh", 0);
    }

    #[test]
    fn fused_all_and_pass_matches_standalone_pass_only_identically() {
        // Multi-chunk contig where only block 1 has filtered query calls,
        // exercising chunk reuse on blocks 0 and 2 and selective PASS re-match on block 1.
        let mut refs = HashMap::new();
        refs.insert("chr1".to_owned(), vec![b'A'; 600_000]);
        let fasta = ReferenceFasta::from_map(refs);

        let mut truth = Vec::new();
        let mut query = Vec::new();
        for block in 0..3 {
            let base = block * 200_000 + 100;
            for j in 0..300 {
                let pos = base + j * 10;
                truth.push(variant(truth.len(), pos, "A", "G", [0, 1], false));
                let mut q = variant(query.len(), pos, "A", "G", [0, 1], false);
                if block == 1 && j % 5 == 0 {
                    q.is_pass = false;
                    q.filter = "LowQual".to_owned();
                }
                query.push(q);
            }
        }

        let fused =
            run_benchmark(truth.clone(), query.clone(), &fasta, None, false, 10_000, false)
                .unwrap();
        let pass_only = run_benchmark(truth, query, &fasta, None, true, 10_000, false).unwrap();

        assert_eq!(fused.passes.len(), 2);
        assert_eq!(fused.passes[1].filter_name, "PASS");
        assert_eq!(
            fused.passes[1].truth_outcomes,
            pass_only.passes[0].truth_outcomes
        );
        assert_eq!(
            fused.passes[1].query_indices,
            pass_only.passes[0].query_indices
        );
        assert_eq!(
            fused.passes[1].query_outcomes,
            pass_only.passes[0].query_outcomes
        );
    }

    #[test]
    fn chunked_matching_matches_unchunked_streaming_identically() {
        // Build a synthetic contig with 3,000 variants separated into multiple
        // wide-gap blocks so `partition_contig_chunks` splits across Rayon tasks.
        let ref_len = 600_000usize;
        let reference = vec![b'A'; ref_len];
        let mut truth = Vec::new();
        let mut query = Vec::new();
        for block in 0..3 {
            let base = block * 200_000 + 100;
            for j in 0..1_000 {
                let pos = base + j * 10;
                truth.push(variant(truth.len(), pos, "A", "G", [0, 1], false));
                if j % 10 != 0 {
                    query.push(variant(query.len(), pos, "A", "G", [0, 1], false));
                }
            }
        }
        let chunks = partition_contig_chunks(&truth, &query);
        assert!(chunks.len() >= 2, "expected multiple chunks, got {}", chunks.len());

        let (chunked_t, chunked_q) = match_contig(&truth, &query, &reference, 10_000, false);
        let mut plain_t = vec![false; truth.len()];
        let mut plain_q = vec![false; query.len()];
        stream_match_slice(
            &truth,
            &query,
            &reference,
            10_000,
            false,
            &mut plain_t,
            &mut plain_q,
        );
        assert_eq!(chunked_t, plain_t);
        assert_eq!(chunked_q, plain_q);
        assert_eq!(chunked_t.iter().filter(|&&b| b).count(), 2_700);
        assert_eq!(chunked_q.iter().filter(|&&b| b).count(), 2_700);
    }

    #[test]
    fn rtg_ga4gh2_fixture_matches_decision_counts() {
        assert_ga4gh_fixture("vcfeval_ga4gh2", 1);
    }

    #[test]
    fn match_cluster_is_deterministic_across_tied_haplotypes() {
        // Two overlapping homozygous edits at the same locus cannot both be
        // applied simultaneously, yielding two distinct HaplotypePairs with
        // identical (score=2, delta=0). Without deterministic tie-breaking,
        // HashMap randomized traversal order picks randomly between them.
        let reference = b"ACGTACGTACGTACGT";
        let truth = vec![
            variant(0, 4, "A", "G", [1, 1], false),
            variant(1, 4, "AC", "T", [1, 1], false),
        ];
        let query = truth.clone();
        let clusters = make_clusters(&truth, &query, 50);
        assert_eq!(clusters.len(), 1);

        for squash_ploidy in [false, true] {
            let mut expected: Option<(Vec<bool>, Vec<bool>)> = None;
            for _ in 0..100 {
                let mut truth_tp = vec![false; truth.len()];
                let mut query_tp = vec![false; query.len()];
                match_cluster(
                    &clusters[0],
                    &truth,
                    &query,
                    reference,
                    100_000,
                    squash_ploidy,
                    &mut truth_tp,
                    &mut query_tp,
                );
                assert_eq!(truth_tp.iter().filter(|v| **v).count(), 1);
                assert_eq!(query_tp.iter().filter(|v| **v).count(), 1);
                if let Some((ref exp_t, ref exp_q)) = expected {
                    assert_eq!(&truth_tp, exp_t);
                    assert_eq!(&query_tp, exp_q);
                } else {
                    expected = Some((truth_tp, query_tp));
                }
            }
            // Lexicographically smallest `selected` among ([true, false], [false, true]) is [false, true].
            assert_eq!(expected.unwrap(), (vec![false, true], vec![false, true]));
        }
    }
}
