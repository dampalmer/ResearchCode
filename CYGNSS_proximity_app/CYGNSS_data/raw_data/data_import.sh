#!/bin/bash

# Download CYGNSS L1 data from PO.DAAC (NASA Earthdata Login required).
#
# Usage:
#   ./data_import.sh YYYYMMDD
#   ./data_import.sh --auth-only YYYYMMDD   # Verify/login only; no downloads
#
# Environment:
#   CYGNSS_EARTHDATA_AUTH_OK=1  Skip credential prompts when ~/.netrc is valid
#                               (set by process_proximity_events.py after one login)

GREP_OPTIONS=''

AUTH_ONLY=0
while [ $# -gt 0 ] && [[ "$1" == -* ]]; do
    case "$1" in
        --auth-only)
            AUTH_ONLY=1
            shift
            ;;
        *)
            echo "Unknown option: $1"
            echo "Usage: $0 [--auth-only] YYYYMMDD"
            exit 1
            ;;
    esac
done

if [ -z "$1" ]; then
    echo "Usage: $0 [--auth-only] YYYYMMDD"
    echo "Example: $0 20250920"
    exit 1
fi

DATE_STR="$1"
# Validate date format (YYYYMMDD)
if ! [[ "$DATE_STR" =~ ^[0-9]{8}$ ]]; then
    echo "Error: Date must be in YYYYMMDD format"
    exit 1
fi

# Format: sYYYYMMDD-000000-eYYYYMMDD-235959
DATE_PATTERN="s${DATE_STR}-000000-e${DATE_STR}-235959"

# NASA-recommended session cookies (see Earthdata curl/wget documentation)
COOKIE_JAR="${HOME}/.urs_cookies"
touch "$COOKIE_JAR"
chmod 0600 "$COOKIE_JAR"

TEST_URL="https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-protected/CYGNSS_L1_V3.2/cyg01.ddmi.${DATE_PATTERN}.l1.power-brcs.a32.d33.nc"

escape_for_netrc() {
    # Earthdata docs: escape backslash, space, and leading # in passwords
    printf '%s' "$1" | sed -e 's/\\/\\\\/g' -e 's/ /\\ /g' -e 's/^#/\\#/'
}

write_earthdata_netrc() {
    local username="$1"
    local password="$2"
    local home_netrc="${HOME}/.netrc"
    local esc_pass
    esc_pass=$(escape_for_netrc "$password")

    if [ -f "$home_netrc" ]; then
        grep -v "urs.earthdata.nasa.gov" "$home_netrc" > "${home_netrc}.tmp" 2>/dev/null || true
        mv "${home_netrc}.tmp" "$home_netrc" 2>/dev/null || true
    fi
    echo "machine urs.earthdata.nasa.gov login ${username} password ${esc_pass}" >> "$home_netrc"
    chmod 0600 "$home_netrc"
}

has_earthdata_netrc() {
    [ -f "${HOME}/.netrc" ] && grep -q "urs.earthdata.nasa.gov" "${HOME}/.netrc" 2>/dev/null
}

probe_earthdata_auth() {
    # HEAD request only (do not download multi-GB files during login checks)
    # -n uses ~/.netrc; -b/-c persist OAuth session per NASA documentation
    local http_code
    http_code=$(curl -s -I -b "$COOKIE_JAR" -c "$COOKIE_JAR" -L -n --max-redirs 20 \
        --connect-timeout 30 --retry 1 --retry-delay 2 \
        -w '%{http_code}' -o /dev/null "$TEST_URL" 2>/dev/null | tail -1)
    [ -z "$http_code" ] && http_code="000"
    echo "$http_code"
}

auth_http_ok() {
    case "$1" in
        200|204|206|301|302|303|304|404)
            # 404 means login worked but this granule is missing for the test date
            return 0
            ;;
        *)
            return 1
            ;;
    esac
}

explain_auth_failure() {
    local http_code="$1"
    echo
    echo "Earthdata authentication failed (HTTP ${http_code})."
    echo
    case "$http_code" in
        401|403)
            echo "Your username or password was rejected, or the PO.DAAC application is not authorized."
            echo "  1. Verify credentials at https://urs.earthdata.nasa.gov/"
            ed_user=$(grep 'urs.earthdata.nasa.gov' "${HOME}/.netrc" 2>/dev/null | sed -n 's/.* login \([^ ]*\).*/\1/p' | head -1)
            echo "  2. Open https://urs.earthdata.nasa.gov/users/${ed_user:-YOUR_USERNAME}/authorized_apps"
            echo "     and approve applications containing \"PO.DAAC\" or \"Physical Oceanography\"."
            echo "  3. If your password contains spaces or special characters, re-enter it when prompted"
            echo "     so it is saved correctly in ~/.netrc (see Earthdata curl documentation)."
            ;;
        500|502|503)
            echo "PO.DAAC returned a server error during login. This is often caused by stale cookies."
            echo "  Run: rm -f ~/.urs_cookies"
            echo "  Then retry authentication."
            ;;
        000)
            echo "Could not reach PO.DAAC (no HTTP response). Check network connectivity and try again."
            ;;
        *)
            echo "Unexpected response from PO.DAAC."
            echo "  Try: rm -f ~/.urs_cookies && bash data_import.sh --auth-only ${DATE_STR}"
            ;;
    esac
    echo
}

clear_earthdata_session() {
    rm -f "$COOKIE_JAR"
    touch "$COOKIE_JAR"
    chmod 0600 "$COOKIE_JAR"
}

verify_earthdata_auth() {
    local http_code
    http_code=$(probe_earthdata_auth)
    if auth_http_ok "$http_code"; then
        [ "$http_code" = "404" ] && echo "Note: Test file not found for ${DATE_STR} (HTTP 404), but login succeeded."
        return 0
    fi

    echo "Auth check returned HTTP ${http_code}; clearing session cookies and retrying once..."
    clear_earthdata_session
    http_code=$(probe_earthdata_auth)
    if auth_http_ok "$http_code"; then
        return 0
    fi

    LAST_AUTH_HTTP_CODE="$http_code"
    return 1
}

earthdata_netrc_username() {
    grep 'urs.earthdata.nasa.gov' "${HOME}/.netrc" 2>/dev/null \
        | sed -n 's/.* login \([^ ]*\).*/\1/p' | head -1
}

prompt_credentials() {
    echo "NASA Earthdata Login is required to download CYGNSS data."
    echo "Register for a free account at: https://urs.earthdata.nasa.gov/"
    echo
    default_user=$(earthdata_netrc_username)
    username=""
    while [ -z "$username" ]; do
        if [ -n "$default_user" ]; then
            read -p "Username (${default_user}): " username
            username=${username:-$default_user}
        else
            read -p "Username: " username
        fi
        if [ -z "$username" ]; then
            echo "Username is required."
        fi
    done
    read -s -p "Password: " password
    echo
    if [ -z "$password" ]; then
        echo "Error: Password is required."
        exit 1
    fi

    read -p "Save credentials to ~/.netrc for future runs? (Y/n): " save_creds
    save_creds=${save_creds:-Y}
    if [ "$save_creds" = "y" ] || [ "$save_creds" = "Y" ]; then
        write_earthdata_netrc "$username" "$password"
        echo "Credentials saved to ~/.netrc"
    else
        echo "Error: ~/.netrc is required for automated PO.DAAC downloads."
        echo "Re-run and choose to save credentials, or create ~/.netrc manually."
        exit 1
    fi
    echo
}

exit_with_error() {
    echo
    echo "Unable to Retrieve Data"
    echo
    echo "$1"
    echo
    echo "Example URL: ${TEST_URL}"
    echo
    exit 1
}

ensure_earthdata_login() {
    local tried_saved=0

    while true; do
        if [ "$tried_saved" = "0" ] && has_earthdata_netrc; then
            tried_saved=1
            echo "Using Earthdata credentials from ~/.netrc"
            if verify_earthdata_auth; then
                return 0
            fi
            echo
            echo "Saved credentials or session could not access PO.DAAC."
            clear_earthdata_session
            echo "Please sign in again."
            echo
        elif [ "$tried_saved" = "0" ]; then
            tried_saved=1
        fi

        prompt_credentials

        if verify_earthdata_auth; then
            return 0
        fi

        explain_auth_failure "${LAST_AUTH_HTTP_CODE:-000}"
        read -p "Try signing in again? (Y/n): " retry
        case "$retry" in
            n|N)
                return 1
                ;;
        esac
        clear_earthdata_session
        echo
    done
}

# Authenticate: try ~/.netrc first, then prompt until login succeeds or user declines
if [ "${CYGNSS_EARTHDATA_AUTH_OK:-}" = "1" ]; then
    if ! has_earthdata_netrc; then
        echo "Error: Earthdata credentials missing from ~/.netrc"
        exit 1
    fi
    if ! verify_earthdata_auth; then
        echo "Earthdata session expired; signing in again."
        clear_earthdata_session
        if ! ensure_earthdata_login; then
            exit 1
        fi
    fi
else
    if ! ensure_earthdata_login; then
        exit 1
    fi
fi

setup_auth_wget() {
    touch "${HOME}/.netrc"
    chmod 0600 "${HOME}/.netrc"
}

if [ "$AUTH_ONLY" = "1" ]; then
    echo "Earthdata authentication successful."
    exit 0
fi

fetch_urls() {
  if command -v curl >/dev/null 2>&1; then
      while read -r line; do
        # Get everything after the last '/'
        filename="${line##*/}"

        # Strip everything after '?'
        stripped_query_params="${filename%%\?*}"

        # Download with error handling - continue on 404, exit on other errors
        http_code=$(curl -f -b "$COOKIE_JAR" -c "$COOKIE_JAR" -L -n --max-redirs 20 -g -o "$stripped_query_params" -w '%{http_code}' -- "$line" 2>&1 | tail -1)
        if [ "$http_code" = "200" ] || [ "$http_code" = "301" ] || [ "$http_code" = "302" ]; then
            echo "Downloaded: $stripped_query_params"
        elif [ "$http_code" = "404" ]; then
            echo "Warning: File not found (404) - $stripped_query_params (satellite may not have data for this date)"
            # Remove empty file if created
            [ -f "$stripped_query_params" ] && rm -f "$stripped_query_params"
        else
            echo "Error: Failed to download $stripped_query_params (HTTP $http_code)"
            [ -f "$stripped_query_params" ] && rm -f "$stripped_query_params"
            # Don't exit on individual file failures, but note the error
        fi
      done;
  elif command -v wget >/dev/null 2>&1; then
      # We can't use wget to poke provider server to get info whether or not URS was integrated without download at least one of the files.
      echo
      echo "WARNING: Can't find curl, use wget instead."
      echo "WARNING: Script may not correctly identify Earthdata Login integrations."
      echo
      setup_auth_wget
      while read -r line; do
        # Get everything after the last '/'
        filename="${line##*/}"

        # Strip everything after '?'
        stripped_query_params="${filename%%\?*}"

        # Download with error handling - continue on 404, note other errors
        if wget --load-cookies "$COOKIE_JAR" --save-cookies "$COOKIE_JAR" --output-document "$stripped_query_params" --keep-session-cookies -- "$line" 2>&1 | grep -q "404"; then
            echo "Warning: File not found (404) - $stripped_query_params (satellite may not have data for this date)"
            [ -f "$stripped_query_params" ] && rm -f "$stripped_query_params"
        elif wget --load-cookies "$COOKIE_JAR" --save-cookies "$COOKIE_JAR" --output-document "$stripped_query_params" --keep-session-cookies -- "$line" 2>&1; then
            echo "Downloaded: $stripped_query_params"
        else
            echo "Error: Failed to download $stripped_query_params"
            [ -f "$stripped_query_params" ] && rm -f "$stripped_query_params"
        fi
      done;
  else
      exit_with_error "Error: Could not find a command-line downloader.  Please install curl or wget"
  fi
}

# Generate URLs for all satellites (01-08)
echo "Generating URLs for date: ${DATE_STR}"
echo "Satellites: 01-08"

# Use unquoted heredoc delimiter to allow variable expansion
fetch_urls <<EDSCEOF
https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-protected/CYGNSS_L1_V3.2/cyg01.ddmi.${DATE_PATTERN}.l1.power-brcs.a32.d33.nc
https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-protected/CYGNSS_L1_V3.2/cyg02.ddmi.${DATE_PATTERN}.l1.power-brcs.a32.d33.nc
https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-protected/CYGNSS_L1_V3.2/cyg03.ddmi.${DATE_PATTERN}.l1.power-brcs.a32.d33.nc
https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-protected/CYGNSS_L1_V3.2/cyg04.ddmi.${DATE_PATTERN}.l1.power-brcs.a32.d33.nc
https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-protected/CYGNSS_L1_V3.2/cyg05.ddmi.${DATE_PATTERN}.l1.power-brcs.a32.d33.nc
https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-protected/CYGNSS_L1_V3.2/cyg06.ddmi.${DATE_PATTERN}.l1.power-brcs.a32.d33.nc
https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-protected/CYGNSS_L1_V3.2/cyg07.ddmi.${DATE_PATTERN}.l1.power-brcs.a32.d33.nc
https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-protected/CYGNSS_L1_V3.2/cyg08.ddmi.${DATE_PATTERN}.l1.power-brcs.a32.d33.nc
EDSCEOF
