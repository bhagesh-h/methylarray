/**
 * Test data of the pipeline: the branch test-datasets of the repository, which has
 * the inputs of the module tests (modules/<tool>/<subtool>/) and of the pipeline
 * tests (pipeline/).
 *
 * In a module test:
 *
 *     def testData = new TestData("ewas/limma")
 *     ... file("$testData/samples.tsv", checkIfExists: true)
 *
 * The branch is downloaded once, when the first test reads from it, and kept in the
 * nf-test work directory until the branch changes. Some inputs are folders, which
 * cannot be staged from a URL. NFT_TESTDATA names a local checkout to use instead.
 */
class TestData {

    static final String URL_BASE = 'https://raw.githubusercontent.com/bhagesh-h/methylarray/test-datasets/'
    static final String ARCHIVE = 'https://codeload.github.com/bhagesh-h/methylarray/tar.gz/refs/heads/test-datasets'

    private static File root
    private final String module

    TestData(String module) {
        this.module = module
    }

    /** Local folder with the data of the module; evaluated only when a test runs */
    @Override
    String toString() {
        def folder = new File(root(), "modules/${module}")
        if (!folder.isDirectory()) throw new FileNotFoundException("No test data for ${module}: ${folder}")
        return folder.path
    }

    /** Value of --pipelines_testdata_base_path in the pipeline tests */
    static String basePath() {
        def local = System.getenv('NFT_TESTDATA')
        return local ? "${new File(local).absolutePath}/".toString() : URL_BASE
    }

    static synchronized File root() {
        if (root) return root
        def local = System.getenv('NFT_TESTDATA')
        root = local ? new File(local).absoluteFile : download()
        return root
    }

    private static File download() {
        def work = new File(System.getenv('NFT_WORKDIR') ?: '.nf-test').absoluteFile
        work.mkdirs()
        Exception failure = null
        for (int attempt = 1; attempt <= 3; attempt++) {
            try {
                def connection = new URL(ARCHIVE).openConnection()
                connection.connectTimeout = 30000
                connection.readTimeout = 120000
                // the entity tag changes with the content of the branch
                def version = (connection.getHeaderField('ETag') ?: "${System.currentTimeMillis()}").replaceAll('[^A-Za-z0-9]', '').take(16)
                def target = new File(work, "test-datasets-${version}")
                if (target.isDirectory()) {
                    connection.inputStream.close()
                    return target
                }
                def part = java.nio.file.Files.createTempDirectory(work.toPath(), 'download-').toFile()
                // task containers may run as another user
                part.setReadable(true, false)
                part.setExecutable(true, false)
                def archive = new File(part, 'branch.tar.gz')
                connection.inputStream.withStream { input -> archive.withOutputStream { output -> output << input } }
                def tar = new ProcessBuilder('tar', '-xzf', archive.path, '-C', part.path, '--strip-components=1').redirectErrorStream(true).start()
                def message = tar.inputStream.text
                if (tar.waitFor() != 0) throw new IOException("tar: ${message}")
                archive.delete()
                if (!part.renameTo(target) && !target.isDirectory()) throw new IOException("could not write ${target}")
                return target
            } catch (IOException e) {
                failure = e
                if (attempt < 3) sleep(10000 * attempt)
            }
        }
        throw new IOException("The test data could not be downloaded from ${ARCHIVE}: ${failure.message}", failure)
    }
}
