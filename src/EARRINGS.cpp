#include <bit>
#include <chrono>
#include <iostream>
#include <string>
#include <vector>
#include <filesystem>
#include <thread>
#include <csignal>
#include <fcntl.h>
#include <unistd.h>
#include <boost/program_options.hpp>
#include <range/v3/all.hpp>
#include <EARRINGS/SE/SE_auto_detect.hpp>
#include <EARRINGS/SE/tag_structure.hpp>
#include <EARRINGS/PE/PE_trimmer.hpp>
#include <EARRINGS/estimate_adapter_from_BAMS.hpp>
#include <EARRINGS/common.hpp>
#include <EARRINGS/skewer/main.hpp>
#include <biovoltron/algo/align/tailor/bidirectional_index.hpp>
#include <biovoltron/file_io/fasta.hpp>

void init_single(int argc, const char* argv[]);
void init_paired(int argc, const char* argv[]);
// smallRNA mode is disabled (2026-12-23) and kept here for whoever wants to fix it: it fails without a terminal
// (stdout is sent back to /dev/tty), and its choice of seed length does not work (every seed trims ~100% of the reads in
// sensitive mode, so the last one wins). It also lacks the 5' adapter, tags and --sam of `single`.
// void init_smallrna(int argc, const char* argv[]);
void init_skewer(int argc, const char* argv[]);
void init_build(int argc, const char* argv[]);

// Parses the options after the mode name (argv[1]). Boost keeps a word that is no option's
// value (e.g. the 1 in `-e 1`) and lets a long option take the next option as its value
// (`--output --sensitive`) without complaint; both are typos here. Only the options in
// may_be_empty (long names) accept an empty string.
boost::program_options::parsed_options parse_options(
    int argc, const char* argv[], const boost::program_options::options_description& opts,
    const std::vector<std::string>& may_be_empty = {}
) {
    auto parsed = boost::program_options::command_line_parser(argc - 1, argv + 1).options(opts).run();
    for (const auto& option : parsed.options) {
        if (option.position_key != -1) {
            throw std::runtime_error("unexpected argument '" + option.value.front() + "'");
        }
        for (const auto& value : option.value) {
            if (value.empty() && ::ranges::find(may_be_empty, option.string_key) == may_be_empty.end()) {
                throw std::runtime_error("the argument for option '--" + option.string_key + "' is empty");
            }
            if (value.starts_with("-")) {
                throw std::runtime_error("the required argument for option '--" + option.string_key + "' is missing (got '" + value + "')");
            }
        }
    }
    return parsed;
}

// skewer has already printed why it failed (e.g. an output it cannot open).
int skewer_failed() {
    std::cerr << "Error: skewer failed; no trimmed output was written\n";
    return EXIT_FAILURE;
}

int main(int argc, const char* argv[]) {
    std::chrono::time_point<std::chrono::steady_clock> start, end;
    start = std::chrono::steady_clock::now();

    std::string ver = GET_EARRINGS_VERSION;
    // smallRNA mode is disabled (see the note at the top of this file); its help lines were
    //     > EARRINGS smallRNA -p index_prefix -1 input1.fq -s 21 -d 25
    //     See EARRINGS single/paired/smallRNA --help for more information about the parameters.
    std::string help = R"(
    *********************************************************************************
    +--------+
    |EARRINGS|
    +--------+
    EARRINGS v)" + ver +
    R"( is an adapter trimmer with no a priori knowledge of adapter sequences.
    Usage:

    (1) Build index for reference sequence. This step is only apply to single-end ada-
        pter detection. 

        > EARRINGS build -r ref_path -p index_prefix

    (2) Single-End/Paired-End adapter trimming

        > EARRINGS single -p index_prefix -1 input1.fq
        > EARRINGS paired -1 input1.fq -2 input2.fq

    (3) Single-End special adapter trimming mode

        > EARRINGS skewer -1 input1.fq -a adapter_seq

    See EARRINGS single/paired/skewer --help for more information about the parameters.
    *********************************************************************************
    )";

    if (argc == 1) {
        std::cout << help << "\n";
        return 0;
    }

    if (std::string(argv[1]) == "single") {
        init_single(argc, argv);

        if (is_bam) {
            const auto tmp_name = (scratch_dir() / "bam_reads.tmp").string();

            std::cerr << "Processing BAM file...\n";
            auto num_records = Process_uBAMs::extract_reads_from_uBAMs(
                ifs_name[0],
                tmp_name
            );
            ifs_name[0] = tmp_name;
            std::cerr << "Finish processing BAM file!\n";
            // check if the number of BAM records is gt than DETECT_N_READS
            if (num_records < DETECT_N_READS) {
                std::cerr << "Warning: Too few BAM records: " << num_records << "\n";
            }
        }

        std::vector<std::vector<std::string>> tags5, tags3;
        std::vector<std::string> names5, names3;

        auto [head_len, adapter3_info] = seat_adapter_auto_detect(ifs_name[0]);  // auto-detect adapter
        const auto& var5 = learnt_variable_5end;

        // input, output, min_len, thread, adapter, quiet flag
        // --min_length is for the insert: the 3' tags still on the read leave it after skewer's
        // length filter (--peel3, or trim_tags3 with --record_tags), so they are added here.
        std::vector<std::string> skewer_args{
            "skewer",
            "-o", ofs_name[0],
            "-l", std::to_string(min_length + tags3_kept_on_read),
            "-t", std::to_string(thread_num),
            "-x", std::get<0>(adapter3_info).substr(0, MAX_TRIM_ADAPTER_LEN),
            "-r", "0.2",
            "-k", "3"
        };
        if (std::get<1>(adapter3_info)) skewer_args.emplace_back("-C");
        // Tags that are not recorded (and an undeclared 3' tag, which never is) are cut off by
        // skewer itself while it writes each read.
        if ((!record_tags || tag_structure3.empty()) && tags3_kept_on_read > 0) {
            skewer_args.insert(skewer_args.end(), {"--peel3", std::to_string(tags3_kept_on_read)});
        }

        if (head_len > 0 || var5) {
            skewer_args.insert(skewer_args.begin() + 1, "");  // "" triggers bStdin=true in skewer GetOpt

            // A write to the pipe after skewer has stopped reading must fail with
            // EPIPE (reported below) instead of killing the process.
            std::signal(SIGPIPE, SIG_IGN);

            int pipefd[2];
            if (pipe(pipefd) != 0) {
                throw std::runtime_error("Failed to create pipe for head trimming");
            }
            // The default pipe holds 64 KiB, so the two sides wait for each other every few
            // hundred reads. Best effort: the limit is /proc/sys/fs/pipe-max-size.
            constexpr int pipe_buffer_size = 1 << 20;
            fcntl(pipefd[1], F_SETPIPE_SZ, pipe_buffer_size);

            std::exception_ptr writer_exc;
            auto writer = std::thread([&]() {
                try {
                    FILE* wfp = fdopen(pipefd[1], "w");
                    setvbuf(wfp, nullptr, _IOFBF, pipe_buffer_size);
                    trim_heads_to_stream(ifs_name[0], head_len, tags5, names5, wfp, var5 ? &*var5 : nullptr);
                    fclose(wfp);
                } catch (...) {
                    writer_exc = std::current_exception();
                    close(pipefd[1]);
                }
            });

            auto skewer_argv = skewer_args
                | ::ranges::views::transform(&std::string::c_str)
                | ::ranges::to<std::vector<const char*>>();

            FILE* rfp = fdopen(pipefd[0], "r");
            setvbuf(rfp, nullptr, _IOFBF, pipe_buffer_size);
            const auto skewer_ret = skewer::mainStream(skewer_argv.size(), skewer_argv.data(), rfp);
            fclose(rfp);

            writer.join();
            if (skewer_ret != 0) return skewer_failed();
            if (writer_exc) std::rethrow_exception(writer_exc);
        } else {
            skewer_args.insert(skewer_args.begin() + 1, ifs_name[0]);

            auto skewer_argv = skewer_args
                | ::ranges::views::transform(&std::string::c_str)
                | ::ranges::to<std::vector<const char*>>();

            if (skewer::main(skewer_argv.size(), skewer_argv.data()) != 0) return skewer_failed();
        }

        if (record_tags) {
            if (!tag_structure3.empty()) trim_tags3(tags3, names3);
            if (!tag_structure5.empty() || !tag_structure3.empty()) export_tags_tsv(names5, tags5, names3, tags3);
        }
    } else if (std::string(argv[1]) == "paired") {
        init_paired(argc, argv);

        if (is_bam) {
            const auto tmp_name1 = (scratch_dir() / "bam_reads1.tmp").string();
            const auto tmp_name2 = (scratch_dir() / "bam_reads2.tmp").string();
            // extract reads are fasta by default
            auto num_records = Process_uBAMs::extract_reads_from_uBAMs(
                ifs_name[0],
                tmp_name1,
                tmp_name2
            );

            // check if the number of BAM records is gt than DETECT_N_READS
            ifs_name[0] = tmp_name1;
            ifs_name[1] = tmp_name2;
            if (num_records < DETECT_N_READS) {
                std::cerr << "Warning: Too few BAM records: " << num_records << "\n";
            }
        }
        try {
            PE_trim();
        } catch (const std::exception& e) {
            std::cerr << "Error: " << e.what() << "\n";
            return EXIT_FAILURE;
        }
#if 0  // smallRNA mode is disabled (2026-12-23) and kept here for whoever wants to fix it: it fails without a terminal
//        (stdout is sent back to /dev/tty), and its choice of seed length does not work (every seed trims ~100% of the reads in
//        sensitive mode, so the last one wins). It also lacks the 5' adapter, tags and --sam of `single`.
    } else if (std::string(argv[1]) == "smallRNA") {
        skewer::cParameter para;
        for (int i = 2; i < argc; ++i)
            if (std::string(argv[i]) == "--sam") {
                std::cerr << "Error: --sam is only supported in `single` mode\n";
                return EXIT_FAILURE;
            }
        init_smallrna(argc, argv);

        if (is_bam) {
            const auto tmp_name = (scratch_dir() / "bam_reads.tmp").string();

            std::cerr << "Processing BAM file...\n";
            auto num_records = Process_uBAMs::extract_reads_from_uBAMs(
                ifs_name[0],
                tmp_name
            );
            ifs_name[0] = tmp_name;
            std::cerr << "Finish processing BAM file!\n";
            // check if the number of BAM records is gt than DETECT_N_READS
            if (num_records < DETECT_N_READS) {
                std::cerr << "Warning: Too few BAM records: " << num_records << "\n";
            }
        }

        std::cout << "\nStart auto-detecting seed length for small RNA mode from " << min_seed_len << " to " << max_seed_len;
        std::map<double, size_t> seed_lens = {};
        std::map<size_t, std::string> adapters = {};
        std::map<size_t, std::string> buffers = {};

        for (seed_len = min_seed_len; seed_len <= max_seed_len; ++seed_len) {
            char buffer[2560];
            if (!freopen("/dev/null", "a", stdout)) {
                perror("Failed to redirect stdout to /dev/null");
                return EXIT_FAILURE;
            }
            setbuf(stdout, buffer);

            auto [head_len, adapter3_info] = seat_adapter_auto_detect(ifs_name[0]);  // auto-detect adapter
            std::cerr << "\nTrying seed length: " << seed_len << " with found adapter: " << std::get<0>(adapter3_info).c_str() << std::endl;

            // input, output, min_len, thread, adapter, quiet flag
            std::string out_len = ofs_name[0] + "_len" + std::to_string(seed_len);
            std::vector<std::string> skewer_args{
                "skewer", ifs_name[0],
                "-o", out_len,
                "-l", std::to_string(min_length),
                "-t", std::to_string(thread_num),
                "-r", "0.2",
                "-x", std::get<0>(adapter3_info)
            };

            auto skewer_argv = skewer_args
                | ::ranges::views::transform(&std::string::c_str)
                | ::ranges::to<std::vector<const char*>>();

            if (skewer::main(skewer_argv.size(), skewer_argv.data()) != 0) return skewer_failed();
            if (!freopen("/dev/tty", "a", stdout)) {
                perror("Failed to redirect stdout to /dev/null");
                return EXIT_FAILURE;
            }

            std::vector<std::string> split;
            boost::iter_split( split, buffer, boost::algorithm::first_finder( "%) t" ));
            boost::iter_split( split, split[0], boost::algorithm::first_finder( "(" ));

            double trimmed = std::stod(split[split.size() -1]);
            std::cerr << " (" << trimmed << "% trimmed)" << std::endl;

            buffers[seed_len] = buffer;
            adapters[seed_len] = std::get<0>(adapter3_info).c_str();
            seed_lens[trimmed] = seed_len;
        }

        std::cout << "\nThe best trimmed(%) result is: " << seed_lens.rbegin()->first << "%, from: "<< std::endl;
        std::cout << "  seed_len: " << seed_lens.rbegin()->second << std::endl;
        std::cout << "  trim-adapter: " << adapters[seed_lens.rbegin()->second] << std::endl;

        std::cout << "\n" << buffers[seed_lens.rbegin()->second] << std::endl;

        for (seed_len = min_seed_len; seed_len <= max_seed_len; ++seed_len) {
            std::string out_len = ofs_name[0] + "_len" + std::to_string(seed_len);
            if (seed_len == seed_lens.rbegin()->second) {
                std::rename((out_len + "-trimmed.fastq").c_str(), (ofs_name[0] + "-trimmed.fastq").c_str());
                std::rename((out_len + "-trimmed.log").c_str(), (ofs_name[0] + "-trimmed.log").c_str());
            }

            std::remove((out_len + "-trimmed.fastq").c_str());
            std::remove((out_len + "-trimmed.log").c_str());
        }
#endif
    } else if (std::string(argv[1]) == "skewer") {
        skewer::cParameter para;
        init_skewer(argc, argv);

        if (is_bam) {
            const auto tmp_name = (scratch_dir() / "bam_reads.tmp").string();

            std::cerr << "Processing BAM file...\n";
            auto num_records = Process_uBAMs::extract_reads_from_uBAMs(
                ifs_name[0],
                tmp_name
            );
            ifs_name[0] = tmp_name;
            std::cerr << "Finish processing BAM file!\n";
            // check if the number of BAM records is gt than DETECT_N_READS
            if (num_records < DETECT_N_READS) {
                std::cerr << "Warning: Too few BAM records: " << num_records << "\n";
            }
        }

        // input, output, min_len, thread, adapter, quiet flag
        std::vector<std::string> skewer_args{
            "skewer", ifs_name[0],
            "-o", ofs_name[0],
            "-l", std::to_string(min_length),
            "-t", std::to_string(thread_num),
            "-r", "0.2",
            "-x", DEFAULT_ADAPTER1
        };

        auto skewer_argv = skewer_args
            | ::ranges::views::transform(&std::string::c_str)
            | ::ranges::to<std::vector<const char*>>();

        if (skewer::main(skewer_argv.size(), skewer_argv.data()) != 0) return skewer_failed();
    } else if (std::string(argv[1]) == "build") {
        init_build(argc, argv);
    } else {
        std::cout << help << "\n";
        return 0;
    }

    end = std::chrono::steady_clock::now();
    std::chrono::duration<double> sec(end - start);
    std::cout << sec.count() << " sec\n";

    return 0;
}


void init_build(int argc, const char* argv[]) {
    std::string usage = R"(
*****************************************************************************
+-----------+
|Build index|
+-----------+
Before conducting single-end adapter trimming , EARRINGS has to prebuild the 
index once for a specific reference which is the source of the target reads.

> EARRINGS build -r hg38.fa -p earrings_idx
*****************************************************************************
)";
    boost::program_options::options_description opts {usage};
    try {
        opts.add_options()
        ("help,h", "Display help message and exit.")
        ("ref_path,r",
         boost::program_options::
            value<std::string>()->required(),
            "Path to the reference sequence, which is the source of reads. (required)")
        ("index_prefix,p",
         boost::program_options::
            value<std::string>()->required(),
            "An user-defined index prefix for index table. (required)")
        ("sa_intv",
         boost::program_options::
            value<int>(),
            "Override the auto-picked SA_INTV (suffix-array sampling "
            "interval). Must be a power of two. By default, SA_INTV is "
            "chosen automatically from the reference's total size.");

        boost::program_options::variables_map vm;
        boost::program_options::store(
            parse_options(argc, argv, opts),
            vm
        );

        boost::program_options::notify(vm);
        if (vm.count("help")) {
            std::cout << usage << "\n";
            exit(0);
        }

        if (vm.count("ref_path") && vm.count("index_prefix")) {
            std::ifstream input(vm["ref_path"].as<std::string>());
            if (!input.is_open()) {
                throw std::runtime_error("Can't open input reference file\n");
            }
            std::vector<biovoltron::FastaRecord<>> records;
            biovoltron::FastaRecord<> fa;
            while (input >> fa) {
                std::ranges::transform(fa.seq, fa.seq.begin(), [](char c) {
                    return c == 'U' ? 'T' : c == 'u' ? 't' : c;
                });
                records.emplace_back(fa.name, fa.seq);
            }

            std::size_t total_bp = 0;
            for (const auto& r : records) total_bp += r.seq.size();
            auto bucket = pick_sa_intv_bucket(total_bp);
            if (vm.count("sa_intv")) {
                const int sa_intv = vm["sa_intv"].as<int>();
                if (sa_intv <= 0 || !std::has_single_bit(static_cast<unsigned>(sa_intv))) {
                    throw std::runtime_error(
                        "--sa_intv must be a positive power of two (got " +
                        std::to_string(sa_intv) + ")");
                }
                // Force the sampled path so a tiny reference's auto-Dense pick can't silently drop this override.
                bucket.dense = false;
                bucket.sa_intv = sa_intv;
            }
            const bool use_64bit = pick_use_64bit_index(total_bp);

            const auto table_path = vm["index_prefix"].as<std::string>() + ".table";
            const char dense_flag = bucket.dense ? char{1} : char{0};
            const char size_flag = use_64bit ? char{1} : char{0};

            // Open the .table only after make_index() succeeds: it throws, e.g.,
            // on duplicate sequence IDs, and a failed build must not leave a
            // truncated index behind (or overwrite a good one).
            auto build_and_save = [&](auto& bidir_index) {
                if (!bucket.dense) bidir_index.set_sa_intv(bucket.sa_intv);
                bidir_index.make_index(records);
                std::ofstream table{table_path, std::ios::binary};
                if (!table) throw std::runtime_error("Can't write index file " + table_path);
                table.write(&dense_flag, 1);
                table.write(&size_flag, 1);
                bidir_index.save(table);
            };

            if (use_64bit) {
                if (bucket.dense) {
                    DenseIndex64 bidir_index{INDEX_LOOKUP_LEN};
                    build_and_save(bidir_index);
                } else {
                    SampledIndex64 bidir_index{INDEX_LOOKUP_LEN};
                    build_and_save(bidir_index);
                }
            } else {
                if (bucket.dense) {
                    DenseIndex32 bidir_index{INDEX_LOOKUP_LEN};
                    build_and_save(bidir_index);
                } else {
                    SampledIndex32 bidir_index{INDEX_LOOKUP_LEN};
                    build_and_save(bidir_index);
                }
            }
        }
    } catch (std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl << opts << std::endl;
        exit(1);
    } catch (...) {
        std::cerr << "Unknown error!" << std::endl << opts << std::endl;
        exit(1);
    }

}

void init_single(int argc, const char* argv[]) {
    std::string usage = R"(
*********************************************************************************
+----------+
|Single End|
+----------+
Single-end adapter trimming. 
EARRINGS detects adapter using alignment-based method. Thus, it is necessary to 
prebuild the index first. For downstream adapter trimming, it is conducted using 
Skewer with adapter parameters passed by EARRINGS automatically.

> EARRINGS single -p earrings_idx -1 input1.fa
> EARRINGS single -p earrings_idx -1 input1.fq
> EARRINGS single -p earrings_idx -1 input1.fq.gz
*********************************************************************************
    )";

    boost::program_options::options_description opts {usage};
    try {
        opts.add_options()
        ("index_prefix,p",
         boost::program_options::
            value<std::string>()->required(),
            "The index prefix for pre-built index table. (required)")
        ("input1,1",
         boost::program_options::
            value<std::string>(&ifs_name[0])->required(),
            "The file path of Single-End reads. (required)")
        ("help,h",
            "Display help message and exit.")
        ("seed_len,d",
         boost::program_options::
            value<size_t>()->default_value(50),
            "A read aligns only if it matches the reference over at least --seed_len "
            "contiguous bases, counting the part of the first --max_5adapter_len bases "
            "that still matches. This seed allows 1 mismatch at most, or none if "
            "--no_mismatch is set. The sequence after the first mismatch past the seed "
            "is reported as a tail.\n"
            "It's recommended to set this to 18 for very short reads like miRNA, "
            "otherwise, it is recommended to set to 50. To read the tails of trimmed "
            "miRNA reads from --sam on a genome, 19 is safer: an 18-nt match there is "
            "often found by chance.")
        ("output,o",
         boost::program_options::
            value<std::string>(&ofs_name[0]),
            "The file prefix of Single-End FastQ output. (default: the input file name without its directory and extensions)")
        ("min_length,m",
         boost::program_options::
            value<size_t>()->default_value(0),
            "Skip the read if it is shorter than --min_length after trimming, i.e. once the adapter and the tags given by -5/-3 are removed.")
        ("thread,t",
         boost::program_options::
            value<size_t>()->default_value(1),
            "The number of threads used to run the program.")
        ("max_align,M",
         boost::program_options::
            value<size_t>()->default_value(10),
            "Maximum number of candidates used in seed finding stage. Reads "
            "exceeding this are treated as too repetitive and dropped. Pass 0 "
            "to remove this cap (still bounded by an internal safety ceiling).")
        ("no_mismatch,e",
         boost::program_options::
            bool_switch(&no_mismatch),
            "By default, EARRINGS can tolerate 1 error base at most if be set as true, "
            "this flag can disable this mismatch toleration mechenism.")
        ("prune_factor,f",
         boost::program_options::
            value<float>()->default_value(0.03),
            "Prune factor used when assembling adapters using the de-brujin graph. Kmer "
            "frequency lower than this value will be skipped.")
        ("adapter,a",
         boost::program_options::
            value<std::string>(),
            "Use this 3' adapter instead of detecting one. An empty string (-a \"\") means the "
            "reads have no 3' adapter, so nothing is trimmed. Without -a the adapter is "
            "detected, and nothing is trimmed if none is found, or if it is in fewer than 0.5% of "
            "the reads read for the detection and --sensitive is not set.")
        ("sensitive",
            "By default, minimum number of kmers must exceed 10 during assembly adapters. "
            "However, if user have confidence that the dataset contains adapters, sensitive "
            "mode would be more suitable.\n"
            "Under sensitive mode, minimum number of kmers (--prune_factor) would not be "
            "restricted.")
        ("max_5adapter_len",
         boost::program_options::
            value<size_t>()->default_value(5),
            "Maximum possible length of the 5' end adapter (the bases before the insert that are not declared with -5). 0 keeps every read from its first base (for reads known to start with the insert).")
        ("fix_ext_len",
         boost::program_options::
            value<size_t>()->default_value(0),
            "Tolerate a mismatch inside the matched region. After a repaired mismatch, keep the "
            "match if it runs at least this many more bases, even when it then stops before the "
            "read end. 0 (default): off, the match must reach the read end. A smaller value "
            "rescues more reads whose error is near the end of the match, but also accepts more "
            "chance matches (mainly against large genomes). A larger value is stricter, but cannot "
            "rescue errors within this many bases of the end. Intended for inserts whose adapter "
            "is already removed; on reads that still carry an adapter it can extend a match a few "
            "bases into the adapter by chance. A suitable value depends on the read length, the reference size "
            "and the error rate, so check it on your own data, e.g. by aligning shuffled copies of "
            "the reads as a negative control. When enabled, consider requiring a longer minimum "
            "match on large references.")
        ("init_kmer_size,k",
         boost::program_options::
            value<size_t>()->default_value(10),
            "The initial size of kmer.")
        ("kmer_step,s",
         boost::program_options::
            value<size_t>()->default_value(5),
            "The step size for increasing kmer.")
        ("5_tag_structure,5",
         boost::program_options::
            value<std::string>()->default_value(""),
            "The structure between the 5' adapter and the insert. "
            "Specify each element as name:length, separated by commas, in the actual order. "
            "Each name must be unique, except \"UMI\", which may appear once in both -5 and -3. "
            "The \"UMI\" tag is added to the read ID (ID:UMI); a UMI on both ends is joined "
            "5' part first into one value, and a part that could not be read is filled with N. "
            "Example: \"UMI:6,cell_bc:8\"")
        ("3_tag_structure,3",
         boost::program_options::
            value<std::string>()->default_value(""),
            "The structure between the insert and the 3' adapter. "
            "Specify each element as name:length, separated by commas, in the actual order. "
            "Each name must be unique, except \"UMI\", which may appear once in both -5 and -3. "
            "The \"UMI\" tag is added to the read ID (ID:UMI); a UMI on both ends is joined "
            "5' part first into one value, and a part that could not be read is filled with N. "
            "Example: \"UMI:6,cell_bc:8\"")
        ("no_auto_tag3",
         boost::program_options::
            bool_switch(),
            "Without -3, EARRINGS removes the bases between the insert and a detected 3' adapter as an "
            "undeclared 3' tag when most reads have the adapter at the same offset (at least 2 nt, "
            "not tail-like bases); they are not recorded. This option only reports the offset instead, "
            "as earlier versions did.")
        ("record_tags",
         boost::program_options::
            bool_switch(),
            "Record the content of the tags given by -5/-3: the UMI is added to the read ID and "
            "all tags are written to <output>.tags.tsv. Without this option the tags are only "
            "removed from the reads, which also saves a pass over the output for 3' tags.")
        ("variable_5end",
         boost::program_options::
            bool_switch(),
            "The 5' part before the insert (5' adapter remnant, 5' tags, template-switching "
            "bases) is not equally long in every read: choose each read's 5' length within 3 "
            "bases of the detected one, from how the reads' insert starts and 5' parts agree. "
            "Learns from all reads, which adds one pass over the input. With -5, 5' tags of a read "
            "with a shorter 5' part are padded with N on the left. With --sam, each read is aligned from its own 5' length.")
        ("sam",
         boost::program_options::
            value<std::size_t>()->implicit_value(0),
            "Also write <output>.sam with each input (untrimmed) read's Tailor "
            "alignment against the reference: the detected 5' adapter and 5' tags (each read's "
            "own 5' length with --variable_5end) are a leading soft-clip, and the trailing soft-clip is the 3' tail plus any 3' tags and adapter. One record "
            "per locus; unmapped reads included; records in input order. This reruns "
            "the search pass separately from adapter detection, so it adds real time "
            "on large files. Bare --sam covers the whole input file; pass a number "
            "(e.g. --sam 50000) to stop after about that many mapped reads.");

        boost::program_options::variables_map vm;
        boost::program_options::store(
            parse_options(argc, argv, opts, {
                "adapter",          // no 3' adapter
                "5_tag_structure",  // no 5' tags
                "3_tag_structure",  // no 3' tags
            }),
            vm
        );

        boost::program_options::notify(vm);

        if (vm.count("help")) {
            std::cout << usage << "\n";
            exit(0);
        }

        if (vm.count("index_prefix")) {
            index_prefix = vm["index_prefix"].as<std::string>();
            if (!std::filesystem::exists(index_prefix + ".table")) {
                throw std::runtime_error(
                    "Index " + index_prefix + ".table "
                    "does not exist! Please build index first."
                );
            }
        }

        thread_num = vm["thread"].as<size_t>();
        if (thread_num > 32) thread_num = 32;

        min_length = vm["min_length"].as<size_t>();

        if (vm.count("seed_len")) {
            seed_len = vm["seed_len"].as<size_t>();
        }

        if (vm.count("max_align")) {
            min_multi = vm["max_align"].as<size_t>();
        }

        if (vm.count("prune_factor")) {
            prune_factor = vm["prune_factor"].as<float>();
            if (prune_factor >= 1.0 || prune_factor < 0.0) {
                std::cout << "prune_factor must be between [0.0, 1.0). Setting it to 0.03.\n";
                prune_factor = 0.03;
            }
        }

        if (vm.count("sensitive")) {
            is_sensitive = true;
        }

        trim_default_adapter3 = false;
        if (vm.count("adapter")) {
            user_adapter3 = vm["adapter"].as<std::string>();
            boost::to_upper(*user_adapter3);
            if (user_adapter3->find_first_not_of("ACGTN") != std::string::npos) {
                throw std::runtime_error("--adapter must contain only A, C, G, T or N");
            }
        }

        if (vm.count("max_5adapter_len")) {
            skipped_5prime_len = vm["max_5adapter_len"].as<size_t>();
        }

        if (vm.count("fix_ext_len")) {
            fix_ext_len = vm["fix_ext_len"].as<size_t>();
        }

        if (vm.count("init_kmer_size")) {
            init_kmer_size = vm["init_kmer_size"].as<size_t>();
        }

        if (vm.count("kmer_step")) {
            kmer_step = vm["kmer_step"].as<size_t>();
        }

        if (vm.count("5_tag_structure") || vm.count("3_tag_structure")) {
            const auto structure_str5 = vm["5_tag_structure"].as<std::string>();
            const auto structure_str3 = vm["3_tag_structure"].as<std::string>();
            if (!structure_str5.empty() || !structure_str3.empty()) {
                parse_tag_structures(structure_str5, structure_str3);
            }
        }

        record_tags = vm["record_tags"].as<bool>();
        auto_tags3 = !vm["no_auto_tag3"].as<bool>();
        if (!record_tags && (umi_index(tag_structure5) != tag_structure5.size() || umi_index(tag_structure3) != tag_structure3.size())) {
            std::cout << "[WARN] a UMI is declared but --record_tags is not set; the UMI will be removed "
                      << "from the reads but not recorded (add --record_tags to put it in the read ID "
                      << "and <output>.tags.tsv)\n";
        }

        if (vm.count("sam")) {
            sam_cap = vm["sam"].as<std::size_t>();
        }
        variable_5end = vm["variable_5end"].as<bool>();

        std::string fa_ext(".fa"), fasta_ext(".fasta");
        if (ifs_name[0].ends_with(".gz")) {
            is_gz_input = true;
            fa_ext.append(".gz");
            fasta_ext.append(".gz");
        }

        if (ifs_name[0].ends_with(".bam")) {
            is_bam = true;
            is_fastq = false;
            fa_ext.append(".bam");
            fasta_ext.append(".bam");
        }
        if (ifs_name[0].ends_with(".ubam")) {
            is_bam = true;
            is_fastq = false;
            fa_ext.append(".ubam");
            fasta_ext.append(".ubam");
        }
        if (ifs_name[0].ends_with("bam.gz")) {
            std::cerr << "Error: Bam mode and gz mode are not compatible.\n";
            exit(1);
        }

        if (ofs_name[0].empty()) ofs_name[0] = default_output_prefix(ifs_name[0]);
        if (is_bam ||
            ifs_name[0].ends_with(fa_ext) ||
            ifs_name[0].ends_with(fasta_ext) ) {
            ofs_name[0] += ".fasta";
            is_fastq = false;
        } else {
            ofs_name[0] += ".fastq";
        }

        ensure_output_dir_exists(ofs_name[0]);
        {
            std::vector<std::string> outputs{trimmed_reads_path(is_fastq), ofs_name[0] + "-trimmed.log"};
            if (sam_cap) outputs.push_back(output_prefix() + ".sam");
            if (record_tags && (!tag_structure5.empty() || !tag_structure3.empty())) outputs.push_back(output_prefix() + ".tags.tsv");
            ensure_outputs_are_not_inputs(outputs, {ifs_name[0]});
        }

        std::cout << std::boolalpha;
        std::cout << "Index prefix: " << index_prefix << std::endl;
        std::cout << "Input file name: " << ifs_name[0] << std::endl;
        std::cout << "Output file name: " << trimmed_reads_path(is_fastq) << std::endl;
        std::cout << "# of threads: " << thread_num << std::endl;
        std::cout << "Is fastq: " << is_fastq << ", Is gz input: " << is_gz_input << ", Is bam: " << is_bam << std::endl;
        std::cout << "Seed length: " << seed_len << ", Max 5' end length before insert: " << skipped_5prime_len << std::endl;
        std::cout << "Max alignment: " << min_multi << ", No mismatch: " << no_mismatch << ", Fix ext len: " << fix_ext_len << std::endl;
        std::cout << "Prune factor: " << prune_factor << ", Sensitive mode: " << is_sensitive << std::endl;
        std::cout << "Min length: " << min_length  << std::endl;
        std::cout << "Adapter: " << (!user_adapter3 ? "auto-detect" : user_adapter3->empty() ? "none" : *user_adapter3) << std::endl;
        std::cout << std::noboolalpha;
    } catch (std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl << opts << std::endl;
        exit(1);
    } catch (...) {
        std::cerr << "Unknown error!" << std::endl << opts << std::endl;
        exit(1);
    }
}


void init_paired(int argc, const char* argv[]) {
    std::string usage = R"(
*******************************************************************************************
+----------+
|Paired End|
+----------+
Paired-end adapter trimming.
EARRINGS takes paired-end FastQ/FastA format input files (dual files), and outputs 
adapter removed FastQ/FastA format output files (dual files).

> EARRINGS paired -1 input1.fa -2 input2.fa
> EARRINGS paired -1 input1.fq -2 input2.fq
> EARRINGS paired -1 input1.fq.gz -2 input2.fq.gz
*******************************************************************************************
)";

    boost::program_options::options_description opts {usage};

    try {
        opts.add_options()
        ("input1,1",
         boost::program_options::
            value<std::string>(&ifs_name[0])->required(),
            "The Paired-end reads input file 1.")
        ("input2,2",
         boost::program_options::
            value<std::string>(&ifs_name[1])->required(),
            "The Paired-end reads input file 2.")
        ("help,h",
            "Display help message and exit.")
        ("output,o",
         boost::program_options::
            value<std::string>(&ofs_name[0]),
            "The Paired-End FastQ output file prefix. (default: the input file 1 name without its directory, extensions and mate marker, plus \"_trimmed\")")
        ("adapter1,a",
         boost::program_options::
            value<std::string>(&DEFAULT_ADAPTER1)->default_value(DEFAULT_ADAPTER1),
            "Alternative adapter 1 if auto-detect mechanism fails.")
        ("adapter2,A",
         boost::program_options::
            value<std::string>(&DEFAULT_ADAPTER2)->default_value(DEFAULT_ADAPTER2),
            "Alternative adapter 2 if auto-detect mechanism fails.")
        ("thread,t",
         boost::program_options::
            value<size_t>()->default_value(1),
            "The number of threads used to run the program.")
        ("min_length,m",
         boost::program_options::
            value<size_t>()->default_value(0),
            "Skip the read if the length of the read is less than this value.")
        ("rc_thres,M",
         boost::program_options::
            value<float>()->default_value(0.7),
            "Mismatch threshold applied in reverse complement scan.")
        ("ss_thres,s",
         boost::program_options::
            value<float>()->default_value(0.9),
            "Mismatch threshold applied in gene portion check.")
        ("as_thres,S",
         boost::program_options::
            value<float>()->default_value(0.8),
            "Mismatch threshold applied in adapter portion check.")
        ("prune_factor,f",
         boost::program_options::
            value<float>()->default_value(0.03),
            "Prune factor used when assembling adapters using the de Bruijn graph. Kmer "
            "frequency lower than the prune factor will be skipped.")
        ("sensitive",
            "By default, minimum number of kmers must exceed 10 during assembly adapters. "
            "However, if user have confidence that the dataset contains adapters, sensitive "
            "mode would be more suitable.\n"
            "Under sensitive mode, minimum number of kmers (--prune_factor) would not be "
            "restricted.");

        boost::program_options::variables_map vm;
        boost::program_options::store (
            parse_options(argc, argv, opts),
            vm
        );

        boost::program_options::notify(vm);
        if (vm.count("help")) {
            std::cout << opts << std::endl;
            exit(0);
        }

        thread_num = vm["thread"].as<size_t>();
        if (thread_num > 32) thread_num = 32;

        min_length = vm["min_length"].as<size_t>();

        if (vm.count("prune_factor")) {
            prune_factor = vm["prune_factor"].as<float>();
            if (prune_factor >= 1.0 || prune_factor < 0.0) {
                std::cout << "prune_factor must be between [0.0, 1.0). Setting it to 0.03.\n";
                prune_factor = 0.03;
            }
        }

        if (vm.count("sensitive")) {
            is_sensitive = true;
        }

        match_rate = (vm["rc_thres"].as<float>() > 0.0 && vm["rc_thres"].as<float>() < 1.0) ? vm["rc_thres"].as<float>() : 0.7;
        seq_cmp_rate = (vm["ss_thres"].as<float>() > 0.0 && vm["ss_thres"].as<float>() < 1.0) ? vm["ss_thres"].as<float>() : 0.9;
        adapter_cmp_rate = (vm["as_thres"].as<float>() > 0.0 && vm["as_thres"].as<float>() < 1.0) ? vm["as_thres"].as<float>() : 0.8;

        std::string fa_ext(".fa"), fasta_ext(".fasta");
        if (ifs_name[0].ends_with(".gz")) {
            is_gz_input = true;
            fa_ext.append(".gz");
            fasta_ext.append(".gz");
        }
        if (ifs_name[0].ends_with(".bam")) {
            is_bam = true;
            is_fastq = false;
            fa_ext.append(".bam");
            fasta_ext.append(".bam");
        }
        if (ifs_name[0].ends_with(".ubam")) {
            is_bam = true;
            is_fastq = false;
            fa_ext.append(".ubam");
            fasta_ext.append(".ubam");
        }
        if (ifs_name[0].ends_with("bam.gz")) {
            std::cerr << "Error: Bam mode and gz mode are not compatible.\n";
            exit(1);
        }

        if (ofs_name[0].empty()) ofs_name[0] = default_paired_output_prefix(ifs_name[0]);
        ofs_name[1] = ofs_name[0];
        if (is_bam ||
            ifs_name[0].ends_with(fa_ext) ||
            ifs_name[0].ends_with(fasta_ext) ) {
            ofs_name[0] += "_1.fasta";
            ofs_name[1] += "_2.fasta";
            is_fastq = false;
        } else {
            ofs_name[0] += "_1.fastq";
            ofs_name[1] += "_2.fastq";
        }

        ensure_output_dir_exists(ofs_name[0]);
        ensure_outputs_are_not_inputs({ofs_name[0], ofs_name[1]}, {ifs_name[0], ifs_name[1]});

        std::cout << std::boolalpha;
        std::cout << "Index prefix: " << index_prefix << std::endl;
        std::cout << "Input file name 1: " << ifs_name[0] << ", Input file name 2:" << ifs_name[1] << std::endl;
        std::cout << "Output file name 1: " << ofs_name[0]<< ", Output file name 2:" << ofs_name[1]  << std::endl;
        std::cout << "# of threads: " << thread_num << std::endl;
        std::cout << "Is fastq: " << is_fastq << ", Is gz input: " << is_gz_input << ", Is bam: " << is_bam << std::endl;
        std::cout << "Prune factor: " << prune_factor << ", Sensitive mode: " << is_sensitive << std::endl;
        std::cout << "Min length: " << min_length << std::endl;
        std::cout << "Match rate: " << match_rate << ", Seq cmp rate: " << seq_cmp_rate << ", Adapter cmp rate: " << adapter_cmp_rate << std::endl;
        std::cout << "Default adapter1: " << DEFAULT_ADAPTER1 << std::endl;
        std::cout << "Default adapter2: " << DEFAULT_ADAPTER2 << std::endl;
        std::cout << std::noboolalpha;
    } catch (std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl << opts << std::endl;
        exit(1);
    } catch (...) {
        std::cerr << "Unknown error!" << std::endl << opts << std::endl;
        exit(1);
    }
}


#if 0  // smallRNA mode is disabled: see the note at the top of this file.
void init_smallrna(int argc, const char* argv[]) {
    std::string usage = R"(
*********************************************************************************
+---------+
|Small RNA|
+---------+
Special small RNA mode Single-end adapter trimming. 
This special mode is designed for small RNA reads, such as miRNA, piRNA, etc.
smallRNA mode will automatically detect the seed length and adapter sequence,
and using Skewer to trim the adapter from the reads (default as sensitive mode).

> EARRINGS smallRNA -p earrings_idx -1 input1.fa
> EARRINGS smallRNA -p earrings_idx -1 input1.fq
> EARRINGS smallRNA -p earrings_idx -1 input1.fq.gz
*********************************************************************************
    )";

    boost::program_options::options_description opts {usage};
    try
    {
        opts.add_options()
        ("index_prefix,p",
         boost::program_options::
            value<std::string>()->required(),
            "The index prefix for pre-built index table. (required)")
        ("input1,1",
         boost::program_options::
            value<std::string>(&ifs_name[0])->required(),
            "The file path of Single-End reads. (required)")
        ("help,h",
            "Display help message and exit.")
        ("min_seed_len,s",
         boost::program_options::
            value<size_t>()->default_value(21),
            "minimum seed length for the special small RNA mode. (default: 21)")
        ("max_seed_len,d",
         boost::program_options::
            value<size_t>()->default_value(25),
            "maximum seed length for the special small RNA mode. (default: 25)")
        ("output,o",
         boost::program_options::
            value<std::string>(&ofs_name[0]),
            "The file prefix of Single-End FastQ output. (default: the input file name without its directory and extensions)")
        ("min_length,m",
         boost::program_options::
            value<size_t>()->default_value(0),
            "Skip the read if the length of the read is less than --min_length after trimming.")
        ("thread,t",
         boost::program_options::
            value<size_t>()->default_value(1),
            "The number of threads used to run the program.")
        ("max_align,M",
         boost::program_options::
            value<size_t>()->default_value(10),
            "Maximum number of candidates used in seed finding stage. Reads "
            "exceeding this are treated as too repetitive and dropped. Pass 0 "
            "to remove this cap (still bounded by an internal safety ceiling).")
        ("no_mismatch,e",
         boost::program_options::
            bool_switch(&no_mismatch),
            "By default, EARRINGS can tolerate 1 error base at most if be set as true, "
            "this flag can disable this mismatch toleration mechenism.")
        ("adapter,a",
         boost::program_options::
            value<std::string>(&DEFAULT_ADAPTER1)->default_value(DEFAULT_ADAPTER1),
            "Alternative adapter if auto-detect mechanism fails.");

        boost::program_options::variables_map vm;
        boost::program_options::store (
            parse_options(argc, argv, opts),
            vm
        );

        boost::program_options::notify(vm);

        if (vm.count("help")) {
            std::cout << usage << "\n";
            exit(0);
        }

        if (vm.count("index_prefix")) {
            index_prefix = vm["index_prefix"].as<std::string>();
            if (!std::filesystem::exists(index_prefix + ".table")) {
                throw std::runtime_error(
                    "Index " + index_prefix + ".table "
                    "does not exist! Please build index first."
                );
            }
        }

        thread_num = vm["thread"].as<size_t>();
        if (thread_num > 32) thread_num = 32;

        is_sensitive = true;
        min_length = vm["min_length"].as<size_t>();

        if (vm.count("min_seed_len")) {
            min_seed_len = vm["min_seed_len"].as<size_t>();
        }

        if (vm.count("max_seed_len")) {
            max_seed_len = vm["max_seed_len"].as<size_t>();
        }

        if (vm.count("max_align")) {
            min_multi = vm["max_align"].as<size_t>();
        }

        if (vm.count("prune_factor")) {
            prune_factor = vm["prune_factor"].as<float>();
            if (prune_factor >= 1.0 || prune_factor < 0.0) {
                std::cout << "prune_factor must be between [0.0, 1.0). Setting it to 0.03.\n";
                prune_factor = 0.03;
            }
        }

        std::string fa_ext(".fa"), fasta_ext(".fasta");
        if (ifs_name[0].ends_with(".gz")) {
            is_gz_input = true;
            fa_ext.append(".gz");
            fasta_ext.append(".gz");
        }

        if (ifs_name[0].ends_with(".bam")) {
            is_bam = true;
            is_fastq = false;
            fa_ext.append(".bam");
            fasta_ext.append(".bam");
        }
        if (ifs_name[0].ends_with(".ubam")) {
            is_bam = true;
            is_fastq = false;
            fa_ext.append(".ubam");
            fasta_ext.append(".ubam");
        }
        if (ifs_name[0].ends_with("bam.gz")) {
            std::cerr << "Error: Bam mode and gz mode are not compatible.\n";
            exit(1);
        }

        if (ofs_name[0].empty()) ofs_name[0] = default_output_prefix(ifs_name[0]);
        if (is_bam ||
            ifs_name[0].ends_with(fa_ext) ||
            ifs_name[0].ends_with(fasta_ext) ) {
            ofs_name[0] += ".fasta";
            is_fastq = false;
        } else {
            ofs_name[0] += ".fastq";
        }

        ensure_output_dir_exists(ofs_name[0]);
        {
            std::vector<std::string> outputs{trimmed_reads_path(is_fastq), ofs_name[0] + "-trimmed.log"};
            for (auto len = min_seed_len; len <= max_seed_len; ++len) {
                const auto out_len = ofs_name[0] + "_len" + std::to_string(len);
                outputs.push_back(out_len + "-trimmed.fastq");
                outputs.push_back(out_len + "-trimmed.log");
            }
            ensure_outputs_are_not_inputs(outputs, {ifs_name[0]});
        }

        std::cout << std::boolalpha;
        std::cout << "Index prefix: " << index_prefix << std::endl;
        std::cout << "Input file name: " << ifs_name[0] << std::endl;
        std::cout << "Output file name: " << trimmed_reads_path(is_fastq) << std::endl;
        std::cout << "# of threads: " << thread_num << std::endl;
        std::cout << "Is fastq: " << is_fastq << ", Is gz input: " << is_gz_input << ", Is bam: " << is_bam << std::endl;
        std::cout << "Seed lengths: " << min_seed_len << "~" << max_seed_len << ", Max alignment: " << min_multi << ", No mismatch: " << no_mismatch << std::endl;
        std::cout << "Prune factor: " << prune_factor << ", Sensitive mode: " << is_sensitive << std::endl;
        std::cout << "Min length: " << min_length << std::endl;
        std::cout << "Default adapter: " << DEFAULT_ADAPTER1 << std::endl;
        std::cout << std::noboolalpha;
    } catch (std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl << opts << std::endl;
        exit(1);
    } catch (...) {
        std::cerr << "Unknown error!" << std::endl << opts << std::endl;
        exit(1);
    }
}
#endif

void init_skewer(int argc, const char* argv[]) {
    std::string usage = R"(
*********************************************************************************
+------+
|Skewer|
+------+
Single-end Skewer Special mode for adapter trimming. 
EARRINGS will not detect the adapter and force trim with the user-provided
adapter sequence via Skewer (default as sensitive mode).

> EARRINGS skewer -1 input1.fa -a adapter_seq
> EARRINGS skewer -1 input1.fq -a adapter_seq
> EARRINGS skewer -1 input1.fq.gz -a adapter_seq
*********************************************************************************
    )";

    boost::program_options::options_description opts {usage};
    try {
        opts.add_options()
        ("input1,1",
         boost::program_options::
            value<std::string>(&ifs_name[0])->required(),
            "The file path of Single-End reads. (required)")
        ("help,h",
            "Display help message and exit.")
        ("output,o",
         boost::program_options::
            value<std::string>(&ofs_name[0]),
            "The file prefix of Single-End FastQ output. (default: the input file name without its directory and extensions)")
        ("min_length,m",
         boost::program_options::
            value<size_t>()->default_value(0),
            "Skip the read if the length of the read is less than --min_length after trimming.")
        ("thread,t",
         boost::program_options::
            value<size_t>()->default_value(1),
            "The number of threads used to run the program.")
        ("adapter,a",
         boost::program_options::
            value<std::string>(&DEFAULT_ADAPTER1)->required(),
            "Adapter squence for trimming.");

        boost::program_options::variables_map vm;
        boost::program_options::store (
            parse_options(argc, argv, opts, {
                "adapter",  // no adapter
            }),
            vm
        );

        boost::program_options::notify(vm);

        if (vm.count("help")) {
            std::cout << usage << "\n";
            exit(0);
        }

        thread_num = vm["thread"].as<size_t>();
        if (thread_num > 32) thread_num = 32;

        is_sensitive = true;
        min_length = vm["min_length"].as<size_t>();

        std::string fa_ext(".fa"), fasta_ext(".fasta");
        if (ifs_name[0].ends_with(".gz")) {
            is_gz_input = true;
            fa_ext.append(".gz");
            fasta_ext.append(".gz");
        }

        if (ifs_name[0].ends_with(".bam")) {
            is_bam = true;
            is_fastq = false;
            fa_ext.append(".bam");
            fasta_ext.append(".bam");
        }
        if (ifs_name[0].ends_with(".ubam")) {
            is_bam = true;
            is_fastq = false;
            fa_ext.append(".ubam");
            fasta_ext.append(".ubam");
        }
        if (ifs_name[0].ends_with("bam.gz")) {
            std::cerr << "Error: Bam mode and gz mode are not compatible.\n";
            exit(1);
        }

        if (ofs_name[0].empty()) ofs_name[0] = default_output_prefix(ifs_name[0]);
        if (is_bam ||
            ifs_name[0].ends_with(fa_ext) ||
            ifs_name[0].ends_with(fasta_ext) ) {
            ofs_name[0] += ".fasta";
            is_fastq = false;
        } else {
            ofs_name[0] += ".fastq";
        }

        ensure_output_dir_exists(ofs_name[0]);
        ensure_outputs_are_not_inputs({trimmed_reads_path(is_fastq), ofs_name[0] + "-trimmed.log"}, {ifs_name[0]});

        std::cout << std::boolalpha;
        std::cout << "Input file name: " << ifs_name[0] << std::endl;
        std::cout << "Output file name: " << trimmed_reads_path(is_fastq) << std::endl;
        std::cout << "# of threads: " << thread_num << std::endl;
        std::cout << "Is fastq: " << is_fastq << ", Is gz input: " << is_gz_input << ", Is bam: " << is_bam << std::endl;
        std::cout << "Sensitive mode: " << is_sensitive << std::endl;
        std::cout << "Min length: " << min_length << std::endl;
        std::cout << "Trimming adapter: " << DEFAULT_ADAPTER1 << std::endl;
        std::cout << std::noboolalpha;
    } catch (std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl << opts << std::endl;
        exit(1);
    } catch (...) {
        std::cerr << "Unknown error!" << std::endl << opts << std::endl;
        exit(1);
    }
}
