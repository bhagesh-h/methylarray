#!/usr/bin/env bash
# retry_network <log file> <command> [args...]
#
# Runs a command and writes its output to the log file. When it fails with a
# network or server error in the output, it is run again after a pause, up to
# four times in all; the pause doubles each time (1, 2 and 4 minutes), because an
# outage of GitHub's file server can last several minutes. Any other failure is returned at once. nf-test and Nextflow
# read several files from GitHub at every start (the nf-test plugin list, the
# nf-core institutional config), and the runners pull images from public
# registries. Nextflow reports a failed download of the institutional config only
# as "Unable to parse config file", and a file that the server does not deliver as
# "No such file or directory: https://...".

NETWORK_ERRORS='HTTP response code: (408|429|5[0-9][0-9])|connection reset|connection refused|TLS handshake timeout|read timed out|connect timed out|UnknownHostException|SocketTimeoutException|SSLHandshakeException|Can.t stage file|Unable to parse config file|No such file or directory: https?://'

retry_network() {
    local log="$1" pause="${RETRY_PAUSE:-60}" try status
    shift
    for try in 1 2 3 4; do
        status=0
        "$@" 2>&1 | tee "$log" || status="${PIPESTATUS[0]}"
        if [ "$status" -eq 0 ]; then return 0; fi
        if [ "$try" -eq 4 ] || ! grep -qiE "$NETWORK_ERRORS" "$log"; then return "$status"; fi
        echo "::warning::Try ${try} of 4 failed with a network error; trying again in ${pause} seconds" >&2
        sleep "$pause"
        pause=$((pause * 2))
    done
}
