// Run the real Cromwell 85 command renderer from the pinned WOMtool JAR.
// This checks URI-to-local-path conversion and shell argument quoting. It does
// not start Cromwell, Docker, PLINK, model fits, or a Terra workflow.
import java.nio.charset.StandardCharsets.UTF_8
import java.nio.file.{Files, Paths}
import com.typesafe.config.ConfigFactory
import languages.wdl.draft3.WdlDraft3LanguageFactory
import scala.collection.mutable
import scala.jdk.CollectionConverters._
import scala.sys.process._
import scala.concurrent.Future
import wom.callable.{CommandTaskDefinition, RuntimeEnvironment}
import eu.timepit.refined.types.numeric.PosInt
import wom.expression.EmptyIoFunctionSet
import wom.types._
import wom.values._
import wom.WomFileMapper

object PgenWomRender extends App {
  val root = Paths.get(args.headOption.getOrElse(".")).toAbsolutePath.normalize()
  val source = Files.readString(root.resolve("workflows/SusieR2.wdl"))
  val factory = new WdlDraft3LanguageFactory(ConfigFactory.parseString("enabled = true"))
  val bundle = factory.getWomBundle(source, None, "", List.empty, List(factory))
    .fold(errors => sys.error(errors.toString), identity)
  for (taskName <- List("PlanPgenSusie", "PreparePgenBatches", "RunPgenSusieBatch"); includeOptional <- List(false, true)) {
    val task = bundle.allCallables(taskName).asInstanceOf[CommandTaskDefinition]
    val cwd = Files.createTempDirectory("susier-wom-render-")
    try {
      val mapping = mutable.Map.empty[String, String]
      val expectedFiles = mutable.Map.empty[String, String]
      val expectedLists = mutable.Map.empty[String, Vector[String]]
      val generatedFiles = mutable.Set.empty[String]
      // The same URI remains a string in the log and becomes a local path for R.
      def plannerUri(name: String): String =
        "gs://bucket/" + name + " 'quoted' \"double\" $(touch PWNED) `touch PWNED`"
      val parameterRows = Vector(
        Vector("PgenManifest", plannerUri("pgen_manifest")),
        Vector("GeneMap", if (includeOptional) plannerUri("gene_map") else "<unset>"),
        Vector("SampleList", if (includeOptional) plannerUri("sample_list") else "<unset>"),
        Vector("MAC", if (includeOptional) "5" else "0"),
        Vector("BatchSize", "1"),
        Vector("CisDistance", "1"))
      def inputValue(typ: WomType, name: String): WomValue = typ match {
        case WomSingleFileType =>
          val uri = if (taskName == "PlanPgenSusie") plannerUri(name) else "gs://bucket/" + name
          val local = cwd.resolve("input 'quoted' \"double\" $(touch PWNED) `touch PWNED` " + name)
          Files.writeString(local, "fixture\n")
          mapping(uri) = local.toString
          expectedFiles(name) = local.toString
          WomSingleFile(uri)
        case array: WomArrayType if name == "parameter_rows" =>
          val rowType = array.memberType.asInstanceOf[WomArrayType]
          WomArray(array, parameterRows.map(row => WomArray(rowType, row.map(WomString(_)))))
        case array: WomArrayType =>
          val members = Vector(0, 1).map(index => inputValue(array.memberType, name + "_" + index))
          expectedLists(name) = Vector(0, 1).map(index => expectedFiles.remove(name + "_" + index).get)
          WomArray(array, members)
        case optional: WomOptionalType =>
          WomOptionalValue(optional.memberType,
            if (includeOptional) Some(inputValue(optional.memberType, name)) else None)
        // Keep support for the original struct input so this test reproduces
        // its failure when run against the old descriptor.
        case composite: WomCompositeType =>
          WomObject(composite.typeMap.map { case (field, fieldType) =>
            field -> inputValue(fieldType, field)
          }, composite)
        case WomBooleanType => WomBoolean(includeOptional)
        case WomIntegerType => WomInteger(if (name == "memory_gb") 24 else if (name == "mac") {
          if (includeOptional) 5 else 0
        } else 1)
        case WomFloatType => WomFloat(if (name == "min_call_rate") 0.95
          else if (name == "cache_memory_gb") 3.25 else 0.0)
        case WomStringType =>
          WomString("qval 'quoted' $(touch PWNED) `touch PWNED`")
        case other => sys.error("Unsupported fixture input type: " + other)
      }
      val inputs = task.inputs.map(input => input -> inputValue(input.womType, input.name)).toMap
      // Do not rewrite the input environment before expression evaluation.
      // Cromwell must map File values while it instantiates the command.
      def localize(value: WomValue): WomValue = WomFileMapper.mapWomFiles(file => {
        val path = mapping.getOrElse(file.value,
          if (mapping.valuesIterator.contains(file.value) || generatedFiles.contains(file.value)) file.value
          else sys.error("Unexpected command File: " + file.value))
        WomSingleFile(path)
      })(value).get
      val runtime = RuntimeEnvironment(cwd.toString, cwd.toString, PosInt.unsafeFrom(1), 16.0, 0L, 0L)
      val io = new EmptyIoFunctionSet {
        override def writeFile(path: String, content: String): Future[WomSingleFile] = {
          val output = cwd.resolve(path)
          Files.writeString(output, content)
          generatedFiles += output.toString
          Future.successful(WomSingleFile(output.toString))
        }
      }
      val command = task.instantiateCommand(inputs, io, localize, runtime)
        .toEither.fold(errors => sys.error(errors.toString), _.commandString)
      Files.writeString(cwd.resolve("command.sh"), command)
      val bin = Files.createDirectory(cwd.resolve("bin"))
      val stub = bin.resolve("Rscript")
      Files.writeString(stub, """#!/usr/bin/env python3
import os, pathlib, sys
pathlib.Path('capture.args').write_bytes(b''.join(os.fsencode(arg) + b'\0' for arg in sys.argv[1:]))
if sys.argv[1].endswith('/plan_pgen_susie.R'):
    output = pathlib.Path(sys.argv[sys.argv.index('--output-dir') + 1])
    batches = output / 'batches'
    batches.mkdir(parents=True)
    for name, extension in [('worklists', 'tsv'), ('phenotype_beds', 'bed')]:
        path = batches / ('batch_000001.' + extension)
        path.write_text('fixture\n')
        (output / ('batch_' + name + '.txt')).write_text(str(path) + '\n')
    for name in ('unique_pgens.tsv', 'batch_pgen_indices.json', 'pgen_batch_indices.json',
                 'batch_within_pgen_indices.json'):
        (output / name).write_text('fixture\n')
elif sys.argv[1].endswith('/prepare_pgen_susie.R'):
    output = pathlib.Path(sys.argv[sys.argv.index('--output-dir') + 1])
    batches = output / 'batches'
    batches.mkdir(parents=True)
    worklists = pathlib.Path(sys.argv[sys.argv.index('--worklists-file') + 1]).read_text().splitlines()
    pathlib.Path('capture.worklists').write_text('\n'.join(worklists) + '\n')
    for number in range(1, len(worklists) + 1):
        for extension in ('pgen', 'pvar', 'psam', 'preparation.json'):
            (batches / ('batch_%06d.' % number + extension)).write_text('fixture\n')
    (output / 'batch_worklists.txt').write_text('\n'.join(worklists) + '\n')
    qc = output / 'qc'
    qc.mkdir()
    for name in ('filtered.pgen', 'filtered.pvar', 'filtered.psam', 'variant_qc.tsv.gz', 'qc.json'):
        (qc / name).write_text('fixture\n')
""")
      assert(stub.toFile.setExecutable(true), "Could not make the recording CLI executable")
      val stdout = new StringBuilder
      val stderr = new StringBuilder
      val exit = Process(Seq("bash", "command.sh"), cwd.toFile,
        "PATH" -> (bin.toString + java.io.File.pathSeparator + sys.env("PATH")))
        .!(ProcessLogger(line => stdout.append(line).append('\n'), line => stderr.append(line).append('\n')))
      assert(exit == 0, "Cromwell-rendered " + taskName + " command failed (optional inputs=" + includeOptional + "):\n" + stderr)
      val actual = new String(Files.readAllBytes(cwd.resolve("capture.args")), UTF_8)
        .split("\u0000", -1).dropRight(1).toVector
      val cli = taskName match {
        case "PlanPgenSusie" => "plan_pgen_susie.R"
        case "PreparePgenBatches" => "prepare_pgen_susie.R"
        case "RunPgenSusieBatch" => "run_pgen_susie_batch.R"
      }
      assert(actual.head == "/opt/r/scripts/" + cli, "Unexpected CLI")
      for ((name, path) <- expectedFiles) {
        val flag = "--" + name.replace('_', '-')
        val index = actual.indexOf(flag)
        assert(index >= 0 && index + 1 < actual.size && actual(index + 1) == path,
          "Cromwell did not pass the exact local path for " + flag + ": " + actual)
      }
      for ((name, paths) <- expectedLists) {
        assert(name == "worklists", "Unexpected File array input: " + name)
        val captured = Files.readAllLines(cwd.resolve("capture.worklists")).asScala.toVector
        assert(captured == paths, "Cromwell did not localize File array members before write_lines: " + captured)
        assert(captured.forall(path => Files.isReadable(Paths.get(path))), "Generated list contains an unreadable input")
        assert(!captured.exists(_.contains("gs://")), "Unresolved cloud URI reached the generated list")
      }
      for (name <- List("sample_list", "ancestry", "variant_list", "additional_genotypes", "genotype_qc_report")
           if taskName == "RunPgenSusieBatch") {
        assert(actual.contains("--" + name.replace('_', '-')) == includeOptional,
          "Incorrect optional file argument: " + name)
      }
      if (taskName == "PlanPgenSusie") {
        assert(actual.contains("--gene-map") == includeOptional, "Incorrect optional gene map argument")
        val parameters = Files.readAllLines(cwd.resolve("plan/parameters.tsv")).asScala.toVector
        val expected = "parameter\tvalue" +: parameterRows.map(_.mkString("\t"))
        assert(parameters == expected, "Planner changed parameter metadata: " + parameters)
      }
      if (taskName == "RunPgenSusieBatch") {
        assert(!actual.exists(_.startsWith("--missing-code")), "Batch CLI received an obsolete missing code")
        val threadsIndex = actual.indexOf("--threads")
        assert(threadsIndex >= 0 && actual(threadsIndex + 1) == "1",
          "Thread limit did not reach the batch CLI")
        val modeIndex = actual.indexOf("--genotype-cache-mode")
        assert(modeIndex >= 0 && actual(modeIndex + 1) == inputs.find(_._1.name == "genotype_cache_mode").get._2.valueString,
          "Genotype cache mode was not safely quoted")
        val cacheMemoryIndex = actual.indexOf("--genotype-cache-memory-gb")
        assert(cacheMemoryIndex >= 0 && actual(cacheMemoryIndex + 1).toDouble == 3.25,
          "Genotype cache memory did not reach the batch CLI")
        val jobMemoryIndex = actual.indexOf("--job-memory-gb")
        assert(jobMemoryIndex >= 0 && actual(jobMemoryIndex + 1).toDouble == 24.0,
          "Allocated task memory did not reach the batch CLI")
      } else {
        assert(actual.find(_.startsWith("--min-call-rate=")).get.split("=", 2)(1).toDouble == 0.95,
          "Call-rate threshold did not reach " + taskName)
      }
      assert(actual.contains(if (includeOptional) "--mac=5" else "--mac=0"),
        "MAC threshold did not reach " + taskName)
      assert(!actual.exists(_.contains("gs://")), "Unresolved cloud input reached " + taskName)
      assert(!Files.exists(cwd.resolve("PWNED")), "File or string argument executed shell code")
      println("Cromwell 85 " + taskName + " command localization passed (optional inputs=" + includeOptional + ")")
    } finally {
      val paths = Files.walk(cwd)
      try paths.iterator().asScala.toVector.sortBy(_.getNameCount).reverse.foreach(Files.delete)
      finally paths.close()
    }
  }
}
