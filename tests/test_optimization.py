"""Offline regression checks: python -m unittest discover -s tests -v."""
import importlib.util
import logging
import csv
import tempfile
import unittest
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys
import subprocess
import shutil
import gzip
import random

import polars as pl
from metamarker_profile import cli
from metamarker_profile.alignment import cigar_metrics, normalize_read_id

spec = importlib.util.spec_from_file_location('ref_builder', Path(__file__).parents[1] / 'scripts/build_ref_files.py')
builder = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = builder
spec.loader.exec_module(builder)


class RegressionTests(unittest.TestCase):
    def test_selected_layout_preserves_existing_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'profile'
            paths = cli.init_paths(str(root), ['16S'], cli.normalize_steps('all'))
            for directory in ('02_marker_reads', '03_align'):
                self.assertTrue((root / directory / '16S').is_dir())
                for marker in ('18S', 'ITS'):
                    self.assertFalse((root / directory / marker).exists())
            self.assertFalse(Path(paths.command_dir).exists())
            cli.write_command(paths, 'align', 's', ['minimap2', '--version'])
            self.assertEqual({p.name for p in Path(paths.command_dir).iterdir()}, {'align'})
            saved = root / '03_align/16S/s.16S.bam'
            saved.write_bytes(b'existing result')
            cli.init_paths(str(root), ['ITS'], ['extract', 'align'])
            self.assertEqual(saved.read_bytes(), b'existing result')
            self.assertTrue((root / '03_align/ITS').is_dir())
            self.assertFalse((root / '03_align/18S').exists())

    def test_abundance_only_layout(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'profile'
            paths = cli.init_paths(str(root), ['16S'], ['abundance'])
            self.assertTrue(Path(paths.abundance_tmp_dir).is_dir())
            self.assertTrue((Path(paths.status_dir) / 'abundance').is_dir())
            for name in ('02_marker_reads', '03_align', 'commands', '.tmp/01_reads_count'):
                self.assertFalse((root / name).exists())

    def test_cli_preflight_and_native_count_layout(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fastq = root / 'reads.fq'
            fastq.write_text('@read1\nACGT\n+\nIIII\n')
            base = [sys.executable, '-m', 'metamarker_profile.cli', '--markers', '16S',
                    '--steps', 'reads_count', '--read-count-method', 'python', '--quiet']
            sample = ['--sample-id', 's', '--r1', str(fastq), '--r2', str(fastq)]
            for flag in ('--dry-run', '--check-deps'):
                out = root / flag.lstrip('-')
                command = base + ['--outdir', str(out), flag]
                if flag == '--dry-run':
                    command += sample
                subprocess.run(command, check=True, capture_output=True)
                self.assertFalse(any(p.is_dir() for p in out.iterdir()))
                self.assertTrue((out / 'run_config.tsv').is_file())
            out = root / 'counts'
            command = base + sample + ['--outdir', str(out)]
            subprocess.run(command, check=True, capture_output=True)
            counts = (out / 'reads_stat.tsv').read_bytes()
            with (out / 'reads_stat.tsv').open() as handle:
                self.assertEqual(next(csv.DictReader(handle, delimiter='\t'))['clean_reads_total'], '2')
            subprocess.run(command, check=True, capture_output=True)
            self.assertEqual((out / 'reads_stat.tsv').read_bytes(), counts)
            self.assertTrue((out / '.checkpoints/reads_count/s.done').is_file())
            for name in ('02_marker_reads', '03_align', 'commands', '.tmp/abundance'):
                self.assertFalse((out / name).exists())

    def test_ids_and_cigar(self):
        registry = builder.IdRegistry()
        names = [registry.unique(x) for x in ['a', 'a', 'a_2', 'a', 'a_2']]
        self.assertEqual(len(names), len(set(names)))
        self.assertEqual(normalize_read_id('R1::abc/1 extra'), 'abc')
        self.assertEqual(cigar_metrics('5H10S80M2I3D8M'), (105, 90, 93))
        with self.assertRaises(ValueError):
            cigar_metrics('10Mbad')

    def test_scheduler(self):
        consumed = []
        def work():
            for i in range(100):
                consumed.append(i)
                yield i, (i,)
        with ThreadPoolExecutor(max_workers=2) as pool:
            results = cli.bounded_tasks(pool, abs, work(), 4)
            first, label = next(results)
            self.assertEqual(len(consumed), 4)
            result = {label: first.result()}
            result.update((label, future.result()) for future, label in results)
        self.assertEqual(result, dict(enumerate(range(100))))

    def test_weighted_abundance(self):
        rows = []
        for length, weight in [(1000, 2), (1000, 1), (2000, 2)]:
            rows.append(dict(target_len=length, read_weight=weight, euk_group='NA',
                             **{r: ('Bacteria' if r == 'domain' else 'taxon') for r in cli.RANKS}))
        with tempfile.TemporaryDirectory() as tmp:
            output = {r: str(Path(tmp) / r) for r in cli.RANKS}
            cli.write_abundance_rows(pl.DataFrame(rows), {'sample_id':'s'}, '16S', 100,
                                     cli.RANKS, output, [])
            for path in output.values():
                fields = Path(path).read_text().strip().split('\t')
                self.assertEqual(fields[7:10], ['5', '100', '50000'])
                self.assertAlmostEqual(float(fields[10]), 5e9 / 100 / 1400, places=5)
                self.assertEqual(fields[11], '1400.00')

    def test_gtdb_strict_import(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fa = root / 'ar53_ssu_reps_r232.fna'
            fa.write_text('>GB_GCA_1.1 d__Archaea;p__P;c__C;o__O;f__F;g__G;s__G species [location=1..4]\nACGU\n')
            records, fastas, stats = builder.process_gtdb([fa], root, builder.IdRegistry(), False, logging.getLogger())
            self.assertEqual(records[0].taxonomy.species, 'G_species')
            self.assertEqual(stats.written, 1)
            self.assertTrue(fastas[0].read_text().endswith('ACGT\n'))
            fa.write_text('>bad no_taxonomy\nACGT\n')
            with self.assertRaises(ValueError):
                builder.process_gtdb([fa], root, builder.IdRegistry(), True, logging.getLogger())

    def test_taxonomy_key_validation(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'taxonomy.tsv'
            header = ['ref_id', 'marker', 'euk_group', *cli.RANKS]
            row = ['001', '16S', 'NA', 'Bacteria', 'P', 'C', 'O', 'F', 'G', 'S']
            path.write_text('\t'.join(header) + '\n' + '\t'.join(row) + '\n')
            cli._abundance_worker_init(str(path), ['16S'], 2)
            self.assertIn('001', cli._TAX_REFS_BY_MARKER['16S'])
            with path.open('a') as out:
                out.write('\t'.join(row) + '\n')
            with self.assertRaises(ValueError):
                cli._abundance_worker_init(str(path), ['16S'], 2)

    def test_builder_process_equivalence(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            silva = root / 'SILVA.fasta'
            silva.write_text('>s1 Bacteria;P;C;O;F;G;S\n' + 'ACGU'*300 + '\n>s2 Eukaryota;Fungi;C;O;F;G;S\nACGT\n')
            unite = root / 'UNITE.fasta'
            unite.write_text('>u1 d__Eukaryota;p__P;c__C;o__O;f__F;g__G;s__S\nACGT\n')
            gtdb = root / 'ssu_r232.fna'
            gtdb.write_text('>GB_GCA_1.1 d__Archaea;p__P;c__C;o__O;f__F;g__G;s__S\n' + 'ACGT'*225 + '\n')
            for source, source_args in [('silva', ['--silva', str(silva)]),
                                        ('gtdb', ['--gtdb-ssu', str(gtdb)])]:
                results = []
                for workers in (1, 2):
                    out = root / f'{source}_{workers}'
                    subprocess.run([sys.executable, str(Path(builder.__file__)), *source_args,
                        '--unite', str(unite), '--outdir', str(out),
                        '--threads', str(workers), '--skip-index', '--no-rich'],
                        check=True, capture_output=True)
                    results.append({p.name: p.read_bytes() for p in out.iterdir() if p.is_file()})
                    self.assertFalse((out / 'combined_16S.shortid.fasta').exists())
                    taxonomy = (out / 'ref_taxonomy.tsv').read_text()
                    if source == 'gtdb':
                        self.assertEqual((out / 'GTDB_r232.16S.shortid.fasta').read_text().count('>'), 1)
                        self.assertIn('GTDB_R232_GB_GCA_1.1', taxonomy)
                        self.assertNotIn('s1\t', taxonomy)
                        self.assertNotIn('s2\t', taxonomy)
                        self.assertEqual(len(taxonomy.splitlines()), 3)
                    else:
                        self.assertFalse((out / 'GTDB_r232.16S.shortid.fasta').exists())
                        self.assertNotIn('GTDB_R232_', taxonomy)
                        self.assertEqual(len(taxonomy.splitlines()), 4)
                self.assertEqual(results[0], results[1])

    def test_ssu_sources_cannot_be_mixed(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / 'mixed'
            result = subprocess.run([sys.executable, str(Path(builder.__file__)),
                '--silva', 'silva.fa', '--gtdb-ssu', 'ssu_r232.fna', '--outdir', str(out)],
                capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('alternative SSU sources', result.stderr)
            self.assertFalse(out.exists())

    def test_independent_reference_index_paths(self):
        args = builder.build_parser().parse_args(['--gtdb-ssu', 'ssu_r232.fna'])
        paths = builder.expected_output_paths(args)
        self.assertIn(args.outdir / 'GTDB_r232.16S.shortid.fasta.mmi', paths)
        self.assertFalse(any('combined_16S' in str(path) for path in paths))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            paths = cli.init_paths(str(root / 'profile'))
            for source in ('silva', 'gtdb'):
                bundle = root / source
                options = ['--ref-dir', str(bundle)]
                if source == 'gtdb':
                    options += ['--ref-16s', str(bundle / 'GTDB_r232.16S.shortid.fasta')]
                args = cli.build_parser().parse_args(options)
                cfg = cli.read_config(args, paths, logging.getLogger())
                self.assertEqual(Path(cfg.taxonomy), bundle / 'ref_taxonomy.tsv')
                self.assertEqual(cfg.index_16s, cfg.ref_16s + '.mmi')
                self.assertEqual(Path(cfg.ref_16s).parent, bundle)
                self.assertEqual('GTDB_r232' in cfg.ref_16s, source == 'gtdb')

    @unittest.skipUnless(shutil.which('minimap2') and shutil.which('samtools'), 'External minimap2/samtools required')
    def test_real_alignment(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rng = random.Random(2026)
            sequence = ''.join(rng.choices('ACGT', k=2000))
            fasta = root / 'ref.fa'
            fasta.write_text('>ref1\n' + sequence + '\n>ref2\n' + sequence + '\n')
            indexes = builder.build_one_minimap2_index(fasta, False, 'minimap2', 2, logging.getLogger())
            for mate, count in [(1,10), (2,8)]:
                with gzip.open(root / f'R{mate}.fq.gz', 'wt') as out:
                    for i in range(count):
                        out.write(f'@read{i}\n{sequence[50*i:50*i+150]}\n+\n' + 'I'*150 + '\n')
            paths = cli.init_paths(str(root / 'out'))
            bam = root / 'out.bam'
            cli.run_minimap2_bam(['minimap2','-a','-x','sr','--secondary=yes','--sam-hit-only',
                '--frag=no','-N','10','-t','2',str(indexes[0]),'-'], root / 'R1.fq.gz', root / 'R2.fq.gz',
                bam, root / 'align.log', 'align', 's', '16S', paths)
            from metamarker_profile.alignment import read_bam_best_hits
            records, stats = read_bam_best_hits(bam, '16S', {'ref1','ref2'}, .97, 100, .8, 0)
            self.assertEqual(len(records), 18)
            self.assertEqual(stats['passed_alignments'], 36)
            self.assertEqual({r['target_id'] for r in records}, {'ref1'})
            self.assertEqual({r['mate'] for r in records}, {'R1', 'R2'})
            taxonomy = root / 'taxonomy.tsv'
            taxonomy.write_text('\t'.join(builder.TAX_HEADER) + '\n' + ''.join(
                '\t'.join([ref, '16S', 'Bacteria', 'NA', 'P', 'C', 'O', 'F', 'G', 'S']) + '\n'
                for ref in ['ref1', 'ref2']))
            args = cli.build_parser().parse_args(['--outdir', paths.outdir, '--markers', '16S',
                '--steps', 'abundance', '--rank', 'all', '--taxonomy', str(taxonomy),
                '--jobs', '2', '--threads-per-sample', '3', '--polars-threads', '2'])
            cfg = cli.read_config(args, paths, logging.getLogger())
            samples = [cli.Sample(i, f's{i}', 'NA', 'NA', 'NA', '', '', {}) for i in (1, 2)]
            Path(paths.clean_out).write_text('sample_id\tclean_reads_total\ns1\t18\ns2\t18\n')
            for sample in samples:
                shutil.copyfile(bam, Path(paths.align_dir) / '16S' / f'{sample.sample_id}.16S.bam')
            cli.run_abundance(samples, cfg, paths, [], logging.getLogger())
            for rank in cli.RANKS:
                table = pl.read_csv(Path(paths.abund_dir) / f'all.marker_rpm.{rank}.long.tsv', separator='\t')
                self.assertEqual(table['taxon_marker_reads'].to_list(), [18, 18])
                self.assertEqual(table['marker_rpm'].to_list(), [1000000, 1000000])

    def test_pair_arbitration(self):
        rows = []
        for pair, mate, target, identity in [('p','R1','a',1.), ('p','R2','b',.99), ('q','R2','b',1.)]:
            rows.append(dict(pair_id=pair, mate=mate, target_id=target, identity=identity,
                             aln_len=100, matches=100, mapq=60, qcov=1., target_len=1000))
        assigned, stats = cli.assign_pairs(pl.DataFrame(rows))
        self.assertEqual(stats['assigned_reads'], 3)
        self.assertEqual(stats['discordant_pairs'], 1)
        self.assertEqual(assigned.filter(pl.col('pair_id') == 'p')['target_id'][0], 'a')


class ReferenceQCTests(unittest.TestCase):
    def record(self, name, domain='Archaea', genus='G', species='S', marker='16S', order='O'):
        return builder.RefTaxonomy(name, marker, builder.Taxonomy(
            domain=domain, phylum='P', klass='C', order=order, family='F', genus=genus, species=species))

    def qc(self, root, pairs):
        fasta = root / 'refs.shortid.fasta'
        taxonomy = root / 'refs.taxonomy.tsv'
        with fasta.open('w') as out:
            for record, sequence in pairs:
                builder.write_fasta_record(out, record.ref_id, sequence)
        result = builder.qc_reference(fasta, taxonomy, [r for r, _ in pairs], 900, 1200, logging.getLogger())
        return fasta, taxonomy, result

    def rows(self, path):
        with path.open() as inp:
            return list(csv.DictReader(inp, delimiter='\t'))

    def test_length_boundaries_and_reverse_complement_conflict(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            pairs = [(self.record('a'), 'A'*899), (self.record('b', species='S1'), 'A'*900),
                     (self.record('c', species='S2'), 'T'*900),
                     (self.record('d', 'Bacteria'), 'C'*1199),
                     (self.record('e', 'Bacteria'), 'C'*1200),
                     (self.record('f', 'Bacteria'), 'C'*1201)]
            fasta, tax, result = self.qc(root, pairs)
            self.assertEqual([r.ref_id for r in result], ['b', 'e', 'f'])
            self.assertEqual(result[0].taxonomy.genus, 'G')
            self.assertEqual(result[0].taxonomy.species, builder.MISSING)
            excluded = self.rows(Path(str(fasta)+'.excluded.tsv'))
            self.assertEqual({r['ref_id'] for r in excluded}, {'a','d'})
            members = self.rows(Path(str(fasta)+'.nr100_members.tsv'))
            self.assertEqual(len(members), 4)
            self.assertEqual(next(r['strand_to_output'] for r in members if r['original_ref_id']=='c'), '-')
            summary = {r['rank']:r for r in self.rows(Path(str(fasta)+'.nr100_rank_summary.tsv'))}
            self.assertEqual(summary['species']['first_conflict_groups'], '1')
            self.assertEqual(summary['species']['total_nr100_groups'], '3')
            self.assertEqual(summary['genus']['label_conflict_groups'], '0')
            self.assertEqual(len(self.rows(tax)), len(list(builder.read_fasta(fasta))))

    def test_missing_is_not_conflict_and_prefix_stops(self):
        rows = [self.record('a', genus=builder.MISSING), self.record('b')]
        tax, conflict, missing = builder.nr100_consensus(rows)
        self.assertEqual(conflict, [])
        self.assertEqual(missing, ['genus'])
        self.assertEqual(tax.family, 'F')
        self.assertEqual(tax.genus, builder.MISSING)
        self.assertEqual(tax.species, builder.MISSING)
        tax, conflict, _ = builder.nr100_consensus([self.record('a', order='O1'),self.record('b', order='O2')])
        self.assertEqual(conflict, ['order'])
        self.assertEqual(tax.klass, 'C')
        self.assertEqual(tax.family, builder.MISSING)

    def test_its_has_no_16s_length_filter_and_ambiguities_are_literal(self):
        with tempfile.TemporaryDirectory() as tmp:
            _, _, result = self.qc(Path(tmp), [
                (self.record('a', domain='Eukaryota', marker='ITS'), 'ACGN'),
                (self.record('b', domain='Eukaryota', marker='ITS'), 'ACGA')])
            self.assertEqual(len(result), 2)

    def test_empty_and_all_filtered_inputs(self):
        for pairs in [[], [(self.record('a'), 'A'*899)]]:
            with tempfile.TemporaryDirectory() as tmp:
                fasta, tax, result = self.qc(Path(tmp), pairs)
                self.assertEqual(result, [])
                self.assertEqual(fasta.stat().st_size, 0)
                self.assertEqual(self.rows(tax), [])
                self.assertEqual(len(self.rows(Path(str(fasta)+'.nr100_rank_summary.tsv'))), 7)

    @unittest.skipUnless(shutil.which('minimap2'), 'External minimap2 required')
    def test_builder_indexes_filtered_nr100_sequences(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rng = random.Random(7)
            sequence = ''.join(rng.choices('ACGT', k=900))
            raw = root / 'ssu_r232.fna'
            raw.write_text(''.join(f'>{name} d__Archaea;p__P;c__C;o__O;f__F;g__G;s__{species}\n{seq}\n'
                                  for name, species, seq in [('a','S1',sequence),('b','S2',sequence),('c','S3',sequence[:-1])]))
            out = root / 'refs'
            subprocess.run([sys.executable, builder.__file__, '--gtdb-ssu', str(raw),
                            '--outdir', str(out), '--index-jobs', '1', '--no-rich'], check=True, capture_output=True)
            fasta = out / 'GTDB_r232.16S.shortid.fasta'
            rows = self.rows(out / 'ref_taxonomy.tsv')
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]['species'], builder.MISSING)
            query = root / 'query.fa'
            query.write_text('>q/1\n'+sequence[200:350]+'\n')
            sam = subprocess.run(['minimap2','-a','-x','sr','--frag=no',str(fasta)+'.mmi',str(query)],
                                 check=True, capture_output=True,text=True).stdout
            sq = [line for line in sam.splitlines() if line.startswith('@SQ')]
            self.assertEqual(len(sq), 1)
            self.assertIn('SN:'+rows[0]['ref_id'], sq[0])
            self.assertEqual(raw.read_text().count('>'), 3)
            # A second run must fail before replacing existing outputs/reports.
            repeat = subprocess.run([sys.executable,builder.__file__,'--gtdb-ssu',str(raw),'--outdir',str(out)],capture_output=True)
            self.assertNotEqual(repeat.returncode, 0)

    @unittest.skipUnless(shutil.which('samtools'), 'External samtools required')
    def test_qcov_boundary(self):
        from metamarker_profile.alignment import read_bam_best_hits
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sam = root / 'reads.sam'
            text = '@HD\tVN:1.6\n@SQ\tSN:ref\tLN:1000\n'
            for name, cigar in [('below/1','119M31S'),('boundary/1','120M30S')]:
                text += '\t'.join([name,'0','ref','1','0',cigar,'*','0','0','A'*150,'I'*150,'NM:i:0'])+'\n'
            sam.write_text(text)
            bam = root / 'reads.bam'
            subprocess.run(['samtools','view','-b','-o',str(bam),str(sam)],check=True,capture_output=True)
            records, stats = read_bam_best_hits(bam,'16S',{'ref'},.97,80,.8,0)
            self.assertEqual([r['query_id'] for r in records], ['boundary/1'])
            self.assertEqual(stats['total_alignments'], 2)

    def test_default_parameters(self):
        args = cli.build_parser().parse_args([])
        self.assertEqual(args.rank, 'genus')
        for marker in ('16s','18s','its'):
            self.assertEqual(getattr(args, 'min_qcov_'+marker), .8)
            self.assertEqual(getattr(args, 'min_aln_len_'+marker), 80)
        args = builder.build_parser().parse_args([])
        self.assertEqual((args.min_length_archaea,args.min_length_bacteria),(900,1200))


if __name__ == '__main__':
    unittest.main()
