from postalign.models import Message, MessageLevel


def test_message() -> None:
    message = Message(3, MessageLevel.WARNING, 'omitted')
    assert str(message) == '[WARNING] 3:omitted'
    assert repr(message) == '<Message [WARNING] 3:omitted>'
    assert message.to_dict() == {'level': 'WARNING', 'message': 'omitted'}
