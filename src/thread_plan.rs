use crate::input::GzipInput;

const PRESSURE_STREAK_TARGET: i8 = 3;
/// One CRAM reader thread cannot keep more decoders than this busy.
const MAX_CRAM_DECODE_THREADS: usize = 8;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct ThreadPlan {
    pub(crate) requested_threads: usize,
    pub(crate) parser_threads: usize,
    pub(crate) shared_slots: usize,
    pub(crate) initial_input_threads: usize,
    pub(crate) initial_worker_threads: usize,
    pub(crate) max_input_threads: usize,
    pub(crate) worker_headroom: usize,
    pub(crate) parallel_gzip: bool,
    /// Each parser thread decompresses its own gzip file.
    pub(crate) inline_gzip: bool,
    pub(crate) adaptive: bool,
    pub(crate) budget_overcommit: usize,
    pub(crate) cram_decode_threads: usize,
    /// HTSlib threads that compress CRAM output for every writer.
    pub(crate) cram_encode_threads: usize,
    pub(crate) cram_order_threads: usize,
    pub(crate) output_writer_threads: usize,
}

impl ThreadPlan {
    pub(crate) fn new(
        requested_threads: usize,
        paired: bool,
        gzip: GzipInput,
    ) -> Result<Self, String> {
        Self::with_parser_threads(requested_threads, if paired { 2 } else { 1 }, paired, gzip)
    }

    pub(crate) fn with_parser_threads(
        requested_threads: usize,
        parser_threads: usize,
        paired: bool,
        gzip: GzipInput,
    ) -> Result<Self, String> {
        if requested_threads == 0 {
            return Err("Thread budget must be greater than 0".into());
        }
        if parser_threads == 0 {
            return Err("Parser thread count must be greater than 0".into());
        }

        let shared_slots = requested_threads.saturating_sub(parser_threads).max(1);
        let budget_overcommit = parser_threads
            .checked_add(shared_slots)
            .ok_or("Thread accounting overflow")?
            .saturating_sub(requested_threads);

        // Decompressing an ordinary gzip stream in parallel costs extra CPU time,
        // so it needs threads that the workers can spare; BGZF blocks cost
        // little extra. Two files already decompress side by side in their
        // parser threads. The smallest budgets are where parallel decoding
        // stopped slowing down tested runs of over a second on an i7-13700K.
        let (desired_input, smallest_budget) = match (paired, gzip) {
            (true, GzipInput::Blocks) => (shared_slots / 4, 16),
            (true, _) => (shared_slots / 3, 24),
            (false, _) => (shared_slots.div_ceil(4), 10),
        };
        let parallel_gzip = gzip != GzipInput::None && requested_threads >= smallest_budget;

        let (initial_input_threads, initial_worker_threads, max_input_threads, adaptive) =
            if parallel_gzip {
                // Routing and output compression are separate live stages.
                // Reserve one shared slot for each before allowing adaptive
                // input decompression to grow.
                let max_input_threads = shared_slots - 2;
                let initial_input_threads = desired_input.min(max_input_threads);
                let initial_worker_threads = shared_slots - initial_input_threads;

                (
                    initial_input_threads,
                    initial_worker_threads,
                    max_input_threads,
                    max_input_threads > 1,
                )
            } else {
                (0, shared_slots, 0, false)
            };

        let worker_headroom = if adaptive {
            // Input decompression never drops below one active worker, so the
            // remaining shared slots are the maximum routing/compression
            // allocation that can become active.
            shared_slots - 1
        } else {
            initial_worker_threads
        };

        Ok(Self {
            requested_threads,
            parser_threads,
            shared_slots,
            initial_input_threads,
            initial_worker_threads,
            max_input_threads,
            worker_headroom,
            parallel_gzip,
            inline_gzip: gzip != GzipInput::None && !parallel_gzip,
            adaptive,
            budget_overcommit,
            cram_decode_threads: 0,
            cram_encode_threads: 0,
            cram_order_threads: 0,
            output_writer_threads: 0,
        })
    }

    pub(crate) fn for_cram(
        requested_threads: usize,
        paired: bool,
        output_is_cram: bool,
    ) -> Result<Self, String> {
        if requested_threads == 0 {
            return Err("Thread budget must be greater than 0".into());
        }

        if requested_threads == 1 {
            // CRAM has a dedicated inline path at this budget: the caller's
            // thread reads, routes, and writes each item without stage threads.
            return Ok(Self {
                requested_threads,
                parser_threads: 1,
                shared_slots: 0,
                initial_input_threads: 0,
                initial_worker_threads: 0,
                max_input_threads: 0,
                worker_headroom: 0,
                parallel_gzip: false,
                inline_gzip: false,
                adaptive: false,
                budget_overcommit: 0,
                cram_decode_threads: 0,
                cram_encode_threads: 0,
                cram_order_threads: 0,
                output_writer_threads: 0,
            });
        }

        if output_is_cram {
            return Ok(Self::for_cram_output(requested_threads));
        }

        let available_after_fixed = requested_threads.saturating_sub(2);
        // Paired reads give the workers more to do per decoded base, so they
        // leave less of the budget for decoding. The reader thread cannot keep
        // more than about eight decoders busy.
        let cram_decode_threads = if paired {
            requested_threads.saturating_sub(2) / 5
        } else {
            requested_threads / 4
        }
        .min(MAX_CRAM_DECODE_THREADS)
        .min(available_after_fixed.saturating_sub(1));
        let initial_worker_threads = (available_after_fixed - cram_decode_threads).max(1);

        Ok(Self {
            requested_threads,
            parser_threads: 1,
            shared_slots: initial_worker_threads,
            initial_input_threads: 0,
            initial_worker_threads,
            max_input_threads: 0,
            worker_headroom: initial_worker_threads,
            parallel_gzip: false,
            inline_gzip: false,
            adaptive: false,
            budget_overcommit: (2 + cram_decode_threads + initial_worker_threads)
                .saturating_sub(requested_threads),
            cram_decode_threads,
            cram_encode_threads: 0,
            cram_order_threads: 0,
            output_writer_threads: 1,
        })
    }

    /// Splits the budget between routing workers, compression, and decoding.
    ///
    /// The reader, writers, and order coordinator only move finished blocks. On
    /// an i7-13700K they and the three pools together used at most about 5% more
    /// CPU time than the budget, so they are not counted against it.
    fn for_cram_output(requested_threads: usize) -> Self {
        let workers = requested_threads.div_ceil(2);
        let cram_decode_threads = (requested_threads - workers)
            .saturating_sub(requested_threads.div_ceil(3))
            .min(MAX_CRAM_DECODE_THREADS);
        let cram_encode_threads = (requested_threads - workers - cram_decode_threads).max(1);
        // One writer keeps up with the pools until about 24 threads.
        let output_writer_threads = if requested_threads >= 24 { 2 } else { 1 };
        Self {
            requested_threads,
            parser_threads: 1,
            shared_slots: workers,
            initial_input_threads: 0,
            initial_worker_threads: workers,
            max_input_threads: 0,
            worker_headroom: workers,
            parallel_gzip: false,
            inline_gzip: false,
            adaptive: false,
            budget_overcommit: 0,
            cram_decode_threads,
            cram_encode_threads,
            cram_order_threads: usize::from(output_writer_threads > 1),
            output_writer_threads,
        }
    }

    pub(crate) fn adaptive_allocation(self) -> Option<AdaptiveAllocation> {
        self.adaptive.then_some(AdaptiveAllocation {
            shared_slots: self.shared_slots,
            input_threads: self.initial_input_threads,
            max_input_threads: self.max_input_threads,
            pressure_streak: 0,
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct AllocationSnapshot {
    pub(crate) input_threads: usize,
    pub(crate) worker_threads: usize,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct AdaptiveAllocation {
    shared_slots: usize,
    input_threads: usize,
    max_input_threads: usize,
    pressure_streak: i8,
}

impl AdaptiveAllocation {
    pub(crate) fn current(self) -> AllocationSnapshot {
        AllocationSnapshot {
            input_threads: self.input_threads,
            worker_threads: self.shared_slots - self.input_threads,
        }
    }

    pub(crate) fn observe(
        &mut self,
        queued_batches: usize,
        queue_capacity: usize,
    ) -> Option<AllocationSnapshot> {
        if queue_capacity == 0 {
            return None;
        }

        let low_watermark = queue_capacity / 4;
        let high_watermark = queue_capacity.saturating_sub(low_watermark);

        if queued_batches >= high_watermark {
            self.pressure_streak = self.pressure_streak.saturating_add(1);
        } else if queued_batches <= low_watermark {
            self.pressure_streak = self.pressure_streak.saturating_sub(1);
        } else {
            self.pressure_streak = 0;
            return None;
        }

        if self.pressure_streak >= PRESSURE_STREAK_TARGET {
            self.pressure_streak = 0;

            if self.input_threads > 1 {
                self.input_threads -= 1;
                return Some(self.current());
            }

            return None;
        }

        if self.pressure_streak <= -PRESSURE_STREAK_TARGET {
            self.pressure_streak = 0;

            if self.input_threads < self.max_input_threads
                && self.shared_slots - self.input_threads > 1
            {
                self.input_threads += 1;
                return Some(self.current());
            }
        }

        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gzip_plan(threads: usize, paired: bool) -> (usize, usize, usize, usize, bool) {
        let plan = ThreadPlan::new(threads, paired, GzipInput::Stream).unwrap();
        assert_ne!(plan.parallel_gzip, plan.inline_gzip);
        assert_eq!(plan.adaptive, plan.parallel_gzip);
        (
            plan.parser_threads,
            plan.initial_input_threads,
            plan.initial_worker_threads,
            plan.worker_headroom,
            plan.parallel_gzip,
        )
    }

    #[test]
    fn single_end_gzip_decodes_in_parallel_from_ten_threads() {
        assert_eq!(gzip_plan(9, false), (1, 0, 8, 8, false));
        assert_eq!(gzip_plan(10, false), (1, 3, 6, 8, true));
    }

    #[test]
    fn paired_gzip_decodes_in_parallel_from_twenty_four_threads() {
        assert_eq!(gzip_plan(23, true), (2, 0, 21, 21, false));
        assert_eq!(gzip_plan(24, true), (2, 7, 15, 21, true));
    }

    #[test]
    fn paired_bgzf_decodes_in_parallel_from_sixteen_threads() {
        let plan = |threads| {
            let plan = ThreadPlan::new(threads, true, GzipInput::Blocks).unwrap();
            assert_ne!(plan.parallel_gzip, plan.inline_gzip);
            (plan.initial_input_threads, plan.initial_worker_threads)
        };
        assert_eq!(plan(15), (0, 13));
        assert_eq!(plan(16), (3, 11));
        assert_eq!(plan(24), (5, 17));
        assert_eq!(plan(64), (15, 47));
    }

    #[test]
    fn uncompressed_input_has_no_gzip_stage() {
        let plan = ThreadPlan::new(64, true, GzipInput::None).unwrap();
        assert!(!plan.parallel_gzip && !plan.inline_gzip && !plan.adaptive);
    }

    #[test]
    fn sixty_four_thread_server_plans_scale() {
        let se = ThreadPlan::new(64, false, GzipInput::Stream).unwrap();
        let pe = ThreadPlan::new(64, true, GzipInput::Stream).unwrap();

        assert_eq!(
            (
                se.parser_threads,
                se.initial_input_threads,
                se.initial_worker_threads,
            ),
            (1, 16, 47)
        );

        assert_eq!(
            (
                pe.parser_threads,
                pe.initial_input_threads,
                pe.initial_worker_threads,
            ),
            (2, 20, 42)
        );
    }

    #[test]
    fn small_budgets_skip_rapidgzip() {
        let se = ThreadPlan::new(4, false, GzipInput::Stream).unwrap();
        let pe = ThreadPlan::new(4, true, GzipInput::Stream).unwrap();

        assert_eq!(
            (
                se.parser_threads,
                se.initial_input_threads,
                se.initial_worker_threads,
            ),
            (1, 0, 3)
        );
        assert_eq!(
            (
                pe.parser_threads,
                pe.initial_input_threads,
                pe.initial_worker_threads,
            ),
            (2, 0, 2)
        );
        assert!(!se.parallel_gzip);
        assert!(!pe.parallel_gzip);
    }

    #[test]
    fn cram_fastq_decode_share_depends_on_read_layout() {
        // (budget, single-end decoders, paired decoders)
        for (budget, single, paired) in [
            (1, 0, 0),
            (2, 0, 0),
            (4, 1, 0),
            (6, 1, 0),
            (8, 2, 1),
            (12, 3, 2),
            (16, 4, 2),
            (24, 6, 4),
            (32, 8, 6),
            (64, 8, 8),
        ] {
            for (is_paired, decode) in [(false, single), (true, paired)] {
                let plan = ThreadPlan::for_cram(budget, is_paired, false).unwrap();
                let writer = usize::from(budget > 1);
                assert_eq!(plan.cram_decode_threads, decode, "budget {budget}");
                assert_eq!(plan.output_writer_threads, writer);
                assert_eq!(plan.budget_overcommit, usize::from(budget == 2));
                if budget > 2 {
                    assert_eq!(1 + decode + writer + plan.initial_worker_threads, budget);
                }
            }
        }
    }

    #[test]
    fn cram_output_pools_share_the_whole_budget() {
        // (budget, workers, compression, decoding, writers)
        for (budget, workers, encode, decode, writers) in [
            (2, 1, 1, 0, 1),
            (3, 2, 1, 0, 1),
            (4, 2, 2, 0, 1),
            (6, 3, 2, 1, 1),
            (8, 4, 3, 1, 1),
            (12, 6, 4, 2, 1),
            (16, 8, 6, 2, 1),
            (24, 12, 8, 4, 2),
            (64, 32, 24, 8, 2),
        ] {
            let plan = ThreadPlan::for_cram(budget, true, true).unwrap();
            assert_eq!(
                (
                    plan.initial_worker_threads,
                    plan.cram_encode_threads,
                    plan.cram_decode_threads,
                    plan.output_writer_threads,
                ),
                (workers, encode, decode, writers),
                "budget {budget}"
            );
        }
        for budget in 2..=256 {
            let plan = ThreadPlan::for_cram(budget, false, true).unwrap();
            assert_eq!(
                plan.initial_worker_threads + plan.cram_encode_threads + plan.cram_decode_threads,
                budget
            );
        }
        let inline = ThreadPlan::for_cram(1, true, true).unwrap();
        assert_eq!((inline.cram_encode_threads, inline.worker_headroom), (0, 0));
    }

    #[test]
    fn high_queue_pressure_moves_slot_to_workers() {
        let plan = ThreadPlan::new(26, true, GzipInput::Stream).unwrap();
        let mut allocation = plan.adaptive_allocation().unwrap();

        assert!(allocation.observe(16, 16).is_none());
        assert!(allocation.observe(16, 16).is_none());
        assert_eq!(
            allocation.observe(16, 16),
            Some(AllocationSnapshot {
                input_threads: 7,
                worker_threads: 17,
            })
        );
    }

    #[test]
    fn low_queue_pressure_moves_slot_to_input() {
        let plan = ThreadPlan::new(10, false, GzipInput::Stream).unwrap();
        let mut allocation = plan.adaptive_allocation().unwrap();

        assert!(allocation.observe(0, 16).is_none());
        assert!(allocation.observe(0, 16).is_none());
        assert_eq!(
            allocation.observe(0, 16),
            Some(AllocationSnapshot {
                input_threads: 4,
                worker_threads: 5,
            })
        );
    }

    #[test]
    fn adaptive_input_growth_preserves_two_output_pipeline_workers() {
        let plan = ThreadPlan::new(10, false, GzipInput::Stream).unwrap();
        let mut allocation = plan.adaptive_allocation().unwrap();

        for _ in 0..12 {
            allocation.observe(0, 16);
        }

        let current = allocation.current();
        assert_eq!(current.input_threads, 7);
        assert_eq!(current.worker_threads, 2);
    }
}
