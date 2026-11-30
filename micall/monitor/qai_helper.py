import json
import logging
import requests

logger = logging.getLogger('qai_helper')

# Response codes that mean "the request itself is wrong", as opposed to "the
# request is fine and the answer might be different next time".
#
# This distinction matters because update_qai.retry_operation retries for
# MAXIMUM_RETRY_TIME (24 hours) on ANY exception, and requests' raise_for_status
# raises HTTPError for every 4xx and 5xx alike. Before this existed, a row that
# QAI permanently refused -- a malformed Proviral row, which QAI answers with
# 422 because the row cannot be stored as sent -- was retried every few minutes
# for a day. The correct fix is to classify the response, not to have the server
# report 5xx instead of 422, which would be a lie about a request that will
# never succeed.
#
# 408 Request Timeout and 429 Too Many Requests are deliberately excluded: both
# are explicitly retryable, and 429's Retry-After is the server telling us to
# come back later. Everything else in the 4xx range is a permanent answer to
# this particular request.
RETRYABLE_CLIENT_STATUS = frozenset({408, 429})


class QaiRequestRejected(Exception):
    """A request QAI permanently refused, as opposed to one that failed.

    Wraps the underlying HTTPError so retry_operation can tell a permanent
    refusal from a transient failure without having to know QAI's status
    codes, and so the reason is not lost when the wrapper re-raises.
    """


def is_permanent_failure(ex: Exception) -> bool:
    """True when retrying `ex` cannot possibly help.

    True for a QAI request rejection (except the two explicitly retryable
    client statuses), and for a malformed URL or an unbuildable request, none of
    which a later identical attempt will change. False for connection errors,
    timeouts, 5xx, and the two retryable client statuses.
    """
    if isinstance(ex, QaiRequestRejected):
        return True
    if isinstance(ex, (requests.exceptions.MissingSchema,
                       requests.exceptions.InvalidURL,
                       requests.exceptions.InvalidSchema)):
        return True
    return False


class Session(requests.Session):
    def __init__(self) -> None:
        super().__init__()
        self.qai_path: str | None = None

    def login(self, qai_path: str, qai_user: str, password: str) -> None:
        """ Login to QAI before calling post_json or get_json.

        @raise RuntimeError: when the QAI server rejects the user and password.
        """
        self.qai_path = qai_path

        response = self.post(qai_path + "/account/login",
                             data={'user_login': qai_user,
                                   'user_password': password})
        response.raise_for_status()

    def _execute_json(self, method, path, data=None):
        """Execute a JSON request without retry logic.
        
        Retries should be handled by the calling code using retry_operation.
        """
        json_data = data and json.dumps(data)
        headers = {'Accept': 'application/json'}
        if json_data:
            headers['Content-Type'] = 'application/json'
        full_path = self.qai_path + path
        response = method(
            full_path,
            data=json_data,
            headers=headers)

        if response.status_code >= 400:
            logger.info("Error response from QAI server %s", full_path)
            logger.info("Response status: %s", response.status_code)
            # The response body is deliberately NOT logged. For a row upload it
            # echoes the submitted row back, which carries the sample name and
            # the contig label, and this log line is operational diagnostics for
            # a path where those are patient-identifying. Status and path are
            # enough to act on; the body can be fetched deliberately by whoever
            # is authorised to see it.

        try:
            response.raise_for_status()
        except requests.exceptions.HTTPError as ex:
            if not (400 <= response.status_code < 500) \
                    or response.status_code in RETRYABLE_CLIENT_STATUS:
                # 5xx is a server fault and is transient by assumption, so it
                # keeps the existing retry behaviour. 408 and 429 are the
                # server asking us to come back, so they do too. Both propagate
                # as a plain HTTPError.
                raise
            # A 4xx that is not one of the two explicitly retryable statuses is
            # a final answer about this particular request.
            raise QaiRequestRejected(
                "QAI refused {path} with status {status}".format(
                    path=path, status=response.status_code)
            ) from ex
        if not response.text.strip():
            return None
        return response.json()

    def post_json(self, path, data):
        """ Post a JSON object to the web server, and return a JSON object.

        @param path the relative path to add to the qai_path used in login()
        @param data a JSON object that will be converted to a JSON string
        @return the response body, parsed as a JSON object
        """
        return self._execute_json(self.post, path, data)

    def get_json(self, path):
        """ Get a JSON object from the web server.

        @param path the relative path to add to QAI server path
        @return the response body, parsed as a JSON object
        """
        return self._execute_json(self.get, path)
